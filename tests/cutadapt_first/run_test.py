#!/usr/bin/env python3
"""--cutadapt_first regression: see README.md."""
import gzip, json, pathlib, random, re, subprocess, sys, tempfile

root = pathlib.Path(__file__).resolve().parents[2]
here = root / 'tests/cutadapt_first'
args = sys.argv[1:]
profile = []
if args[:1] == ['--profile']:
    profile, args = ['-profile', args[1]], args[2:]
nextflow = args or ['nextflow']

ADAPTER = 'TGGAATTCTCGGGTGCCAAGG'
MISMATCHED = 'TGGACTTCTCGGGTGCCAAGG'  # one substitution in the first ten bases
# UMIs on both sides of the insert; the adapter-anchored pattern is the one the default order needs.
ANCHORED_TO_ADAPTER = '^(?P<umi_1>.{4}).*?(?P<umi_2>.{4})(?P<discard_1>TGGAATTCTC.*)$'
ANCHORED_TO_READ_END = '^(?P<umi_1>.{4}).*?(?P<umi_2>.{4})$'

rng = random.Random(1)
insert = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
# name: (5' UMI, insert, 3' UMI, what follows the 3' UMI)
READS = {
    'full':         ('ACGT', insert(30), 'GACA', ADAPTER[:12]),
    'mismatch':     ('TTAA', insert(30), 'CTAC', MISMATCHED[:12]),
    'partial':      ('GGCC', insert(37), 'AGCA', ADAPTER[:5]),
    'edge':         ('CATC', insert(21), 'TCGA', ADAPTER),
    'short':        ('AACC', insert(14), 'GGAC', ADAPTER),
    'umisonly':    ('GTGT', '',         'CACA', ADAPTER),
    'adapteronly': ('',     '',         '',     ADAPTER),
}


def run(run_dir, params, expect_ok=True):
    run_dir.mkdir()
    params_file = run_dir / 'params.json'
    params_file.write_text(json.dumps(params))
    cmd = nextflow + ['-C', str(here / 'nextflow.config'), 'run', str(here / 'main.nf')] + profile + \
        ['-params-file', str(params_file), '-ansi-log', 'false']
    r = subprocess.run(cmd, cwd=str(run_dir), universal_newlines=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout)
    assert (r.returncode == 0) == expect_ok, 'exit %d, expected ok=%s' % (r.returncode, expect_ok)
    processes = sorted(name.split(':')[-1] for name in re.findall(r'Submitted process > (\S+)', r.stdout))
    return r.stdout, processes


def records(path):
    """FASTQ as {read name: (UMI in the header, sequence)}."""
    with gzip.open(str(path), 'rt') as f:
        lines = f.read().splitlines()
    out = {}
    for header, sequence in zip(lines[0::4], lines[1::4]):
        name, _, umi = header[1:].split()[0].rpartition('_')
        out[name or umi] = (umi if name else '', sequence)
    return out


def expected(names, cut_end=0, three_prime_umi_in_header=True):
    out = {}
    for name in names:
        umi5, ins, umi3, _ = READS[name]
        sequence = ins if three_prime_umi_in_header else ins + umi3
        if cut_end:
            sequence = sequence[cut_end:] if cut_end > 0 else sequence[:cut_end]
        out[name] = (umi5 + umi3 if three_prime_umi_in_header else umi5, sequence)
    return out


def published(run_dir):
    return sorted(p.name for p in (run_dir / 'results/preprocessed').iterdir())


CUTADAPT_LOGS = ['sample.cutadapt_cut.log', 'sample.cutadapt_filter.log', 'sample.cutadapt_trim.log']
CUTADAPT_FIRST_LOGS = sorted(CUTADAPT_LOGS + ['sample.cutadapt_quality.log'])

with tempfile.TemporaryDirectory(prefix='cutadapt-first-') as temp:
    d = pathlib.Path(temp).resolve()
    with gzip.open(str(d / 'reads.fastq.gz'), 'wt') as f:
        for name, parts in READS.items():
            sequence = ''.join(parts)
            f.write('@%s\n%s\n+\n%s\n' % (name, sequence, 'I' * len(sequence)))
    (d / 'samplesheet.csv').write_text('sample,fastq\nsample,%s\n' % (d / 'reads.fastq.gz'))
    base = dict(input=str(d / 'samplesheet.csv'), adapter_threeprime=ADAPTER)

    # 1. Default order: UMI extraction, then the three cutadapt steps in one task. The pattern has to
    #    match the adapter itself, so reads with a sequencing error in it or with little of it are lost.
    out, processes = run(d / 'default', dict(base, umi_pattern=ANCHORED_TO_ADAPTER))
    assert processes == ['CUTADAPT', 'UMITOOLS_EXTRACT'], processes
    assert records(d / 'default/results/preprocessed/sample.filtered.fastq.gz') == expected(['full', 'edge'])
    assert published(d / 'default') == sorted(CUTADAPT_LOGS + [
        'sample.trimmed.fastq.gz', 'sample.cut.fastq.gz', 'sample.filtered.fastq.gz']), published(d / 'default')
    assert 'TRIMMED: sample.trimmed.fastq.gz' in out and 'LOGS: ' + ' '.join(CUTADAPT_LOGS) in out
    print('PASS case 1: default order unchanged; adapter-anchored pattern loses the mismatch and partial reads')

    # 2. --cutadapt_first: adapter trimming, UMI extraction, then cutting and length filtering.
    #    The pattern is anchored to the end of the trimmed read and every read with an insert is kept.
    out, processes = run(d / 'first', dict(base, umi_pattern=ANCHORED_TO_READ_END, cutadapt_first=True))
    assert processes == ['CUTADAPT_CUT_FILTER', 'CUTADAPT_TRIM', 'UMITOOLS_EXTRACT'], processes
    preprocessed = d / 'first/results/preprocessed'
    kept = ['full', 'mismatch', 'partial', 'edge']
    assert records(preprocessed / 'sample.filtered.fastq.gz') == expected(kept)
    # Before length filtering: 'short' and 'umisonly' are still there, 'adapteronly' has no UMI to extract.
    assert records(preprocessed / 'sample.cut.fastq.gz') == expected(kept + ['short', 'umisonly'])
    # The first cutadapt step still holds the UMIs in the read sequence.
    trimmed = records(preprocessed / 'sample.adapter_trimmed.fastq.gz')
    assert trimmed == {name: ('', ''.join(parts[:3])) for name, parts in READS.items()}, trimmed
    assert records(preprocessed / 'sample.trimmed.fastq.gz') == expected(kept + ['short', 'umisonly'])
    assert published(d / 'first') == sorted(CUTADAPT_FIRST_LOGS + [
        'sample.adapter_trimmed.fastq.gz', 'sample.trimmed.fastq.gz',
        'sample.cut.fastq.gz', 'sample.filtered.fastq.gz']), published(d / 'first')
    assert 'TRIMMED: sample.trimmed.fastq.gz' in out and 'LOGS: ' + ' '.join(CUTADAPT_FIRST_LOGS) in out
    filter_log = (preprocessed / 'sample.cutadapt_filter.log').read_text()
    assert re.search(r'Total reads processed:\s+6\b', filter_log) and re.search(r'Reads that were too short:\s+2\b', filter_log)
    print('PASS case 2: --cutadapt_first keeps every read with an insert, with both UMIs in the header')

    # 3. --cut_end still acts after UMI extraction (UMIs intact), and the length filter after that
    #    ('edge' has a 21 nt insert, 19 nt once cut).
    for cut_end in (-2, 2):
        run_dir = d / ('cut%d' % cut_end)
        run(run_dir, dict(base, umi_pattern=ANCHORED_TO_READ_END, cutadapt_first=True, cut_end=cut_end))
        assert records(run_dir / 'results/preprocessed/sample.filtered.fastq.gz') == \
            expected(['full', 'mismatch', 'partial'], cut_end=cut_end)
    print('PASS case 3: bases are cut from read ends after UMI extraction, and reads filtered on length last')

    # 4. A 5' UMI given as a string pattern also works in this order, including reads left shorter than the UMI.
    out, processes = run(d / 'string', dict(base, umi_pattern='NNNN', umi_extract_method='string', cutadapt_first=True))
    assert records(d / 'string/results/preprocessed/sample.filtered.fastq.gz') == \
        expected(['full', 'mismatch', 'partial', 'edge'], three_prime_umi_in_header=False)
    # 'adapteronly' is empty once trimmed and would stop UMI-tools, so the trimming step drops it.
    assert 'adapteronly' not in records(d / 'string/results/preprocessed/sample.adapter_trimmed.fastq.gz')
    print('PASS case 4: string pattern with --cutadapt_first')

    # 5. Without trimming there is no order to change: a warning, and the default path.
    out, processes = run(d / 'no_trim', dict(base, umi_pattern=ANCHORED_TO_ADAPTER, cutadapt_first=True, skip_trimming=True))
    assert processes == ['UMITOOLS_EXTRACT'], processes
    assert '--cutadapt_first has no effect' in out
    print('PASS case 5: --cutadapt_first with --skip_trimming warns and changes nothing')

    # 6. A read with no adapter at all (insert longer than the read). With --cutadapt_first its last
    #    bases are taken as the 3' UMI; --discard_untrimmed removes it, in either order.
    NO_ADAPTER = 'AGAG' + insert(46)
    with gzip.open(str(d / 'reads_no_adapter.fastq.gz'), 'wt') as f:
        for name, sequence in [(n, ''.join(p)) for n, p in READS.items()] + [('noadapter', NO_ADAPTER)]:
            f.write('@%s\n%s\n+\n%s\n' % (name, sequence, 'I' * len(sequence)))
    (d / 'samplesheet_no_adapter.csv').write_text('sample,fastq\nsample,%s\n' % (d / 'reads_no_adapter.fastq.gz'))
    first = dict(base, input=str(d / 'samplesheet_no_adapter.csv'), umi_pattern=ANCHORED_TO_READ_END, cutadapt_first=True)
    run(d / 'kept', first)
    assert records(d / 'kept/results/preprocessed/sample.filtered.fastq.gz') == \
        dict(expected(kept), noadapter=(NO_ADAPTER[:4] + NO_ADAPTER[-4:], NO_ADAPTER[4:-4]))
    run(d / 'discarded', dict(first, discard_untrimmed=True))
    assert records(d / 'discarded/results/preprocessed/sample.filtered.fastq.gz') == expected(kept)
    out, processes = run(d / 'discarded_default', dict(first, cutadapt_first=False, discard_untrimmed=True,
                                                       umi_pattern='NNNN', umi_extract_method='string'))
    assert processes == ['CUTADAPT', 'UMITOOLS_EXTRACT'], processes
    assert records(d / 'discarded_default/results/preprocessed/sample.filtered.fastq.gz') == \
        expected(kept, three_prime_umi_in_header=False)
    out, processes = run(d / 'no_adapter_given', dict(first, discard_untrimmed=True, adapter_threeprime=None), expect_ok=False)
    assert processes == [] and '--discard_untrimmed needs an adapter sequence' in out
    print('PASS case 6: --discard_untrimmed removes the read without adapter, and is refused without an adapter sequence')

    # 7. Three UMI bases followed by one additional base: cut_end must remove
    #    that fourth base, leaving all three barcode bases in the header.
    three_base_expected = {name: (READS[name][0][:3], READS[name][1] + READS[name][2]) for name in kept}
    for label, changes in (
        ('default', dict(cutadapt_first=False)),
        ('first', dict(cutadapt_first=True)),
        ('native', dict(cutadapt_umi_5p=3, cutadapt_umi_3p=0, skip_umi_extract=True, umi_separator='_')),
    ):
        run_dir = d / ('three-base-' + label)
        run(run_dir, dict(base, umi_pattern='NNN', umi_extract_method='string', cut_end=1, **changes))
        assert records(run_dir / 'results/preprocessed/sample.filtered.fastq.gz') == three_base_expected
    print('PASS case 7: 3 nt 5-prime UMI plus cut_end 1 preserves the barcode in all three extraction routes')

    # 8. Quality trimming must neither delete a 3-prime UMI before extraction
    #    nor leave low-quality insert bases protected by a high-quality UMI tail.
    umi5, ins, umi3, adapter = READS['full']
    sequence = umi5 + ins + umi3 + adapter
    quality_input = d / 'quality.fastq.gz'
    with gzip.open(str(quality_input), 'wt') as f:
        qualities = {
            'lowbarcode': 'I' * (len(umi5) + len(ins)) + '!' * (len(umi3) + len(adapter)),
            'lowinsert': 'I' * (len(umi5) + len(ins) - 2) + '!!' + 'I' * (len(umi3) + len(adapter)),
        }
        for name, quality in qualities.items():
            f.write('@%s\n%s\n+\n%s\n' % (name, sequence, quality))
    quality_sheet = d / 'quality.csv'
    quality_sheet.write_text('sample,fastq\nsample,%s\n' % quality_input)
    for cut in (0, -1):
        run_dir = d / ('quality%d' % cut)
        run(run_dir, dict(base, input=str(quality_sheet), cutadapt_first=True,
                          umi_pattern=ANCHORED_TO_READ_END, cut_end=cut))
        assert records(run_dir / 'results/preprocessed/sample.filtered.fastq.gz') == {
            'lowbarcode': (umi5 + umi3, ins[:cut] if cut else ins),
            'lowinsert': (umi5 + umi3, ins[:len(ins) - 2 + cut]),
        }
        with gzip.open(str(run_dir / 'results/preprocessed/sample.filtered.fastq.gz'), 'rt') as f:
            lines = f.read().splitlines()
        assert all(q == 'I' * len(s) for s, q in zip(lines[1::4], lines[3::4]))
        assert records(run_dir / 'results/preprocessed/sample.trimmed.fastq.gz') == {
            'lowbarcode': (umi5 + umi3, ins), 'lowinsert': (umi5 + umi3, ins[:-2]),
        }
    print('PASS case 8: quality trimming protects UMIs, precedes cut_end and reaches the Ribocutter input')

print('ALL PASS')
