#!/usr/bin/env python3
"""Reference reuse regression: see README.md."""
import gzip, json, pathlib, re, shutil, subprocess, sys, tempfile

root = pathlib.Path(__file__).resolve().parents[2]
here = root / 'tests/reference_reuse'
nextflow = sys.argv[1:] or ['nextflow']


def run(run_dir, params, expect_ok=True):
    run_dir.mkdir()
    params_file = run_dir / 'params.json'
    params_file.write_text(json.dumps(params))
    cmd = nextflow + ['-C', str(here / 'nextflow.config'), 'run', str(here / 'main.nf'),
                      '-params-file', str(params_file), '-ansi-log', 'false']
    r = subprocess.run(cmd, cwd=run_dir, universal_newlines=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout)
    assert (r.returncode == 0) == expect_ok, f'exit {r.returncode}, expected ok={expect_ok}'
    submitted = re.findall(r'Submitted process > (\S+)', r.stdout)
    return r.stdout, [name.split(':')[-1] for name in submitted]


def premap_prefixes(run_dir):
    logs = sorted((run_dir / 'work').glob('*/*/*.premap.log'))
    assert len(logs) == 2, logs
    texts = [log.read_text().strip() for log in logs]
    assert all(t.startswith('PASS: index prefix ') for t in texts), texts
    return [t.split('PASS: index prefix ')[1] for t in texts]


with tempfile.TemporaryDirectory(prefix='reference-reuse-') as temp:
    d = pathlib.Path(temp)
    (d / 'genome.fa').write_text('>chrT\n' + 'ACGT' * 10 + '\n')
    (d / 'genes.gtf').write_text('chrT\ttest\tgene\t1\t40\t.\t+\t.\tgene_id "g1";\n')
    (d / 'contaminants.fa').write_text('>rRNA\n' + 'TTGA' * 10 + '\n')
    with gzip.open(d / 'reads.fastq.gz', 'wt') as f:
        f.write('@r\nACGT\n+\nIIII\n')
    # Supplied so the test launches neither STAR nor the transcript info tasks.
    (d / 'star').mkdir()
    (d / 'tx.transcript_info.tsv').write_text('transcript_id\n')
    (d / 'tx.fa').write_text('>t1\nACGT\n')
    base = dict(fasta=str(d / 'genome.fa'), gtf=str(d / 'genes.gtf'),
                contaminants_fasta=str(d / 'contaminants.fa'), reads=str(d / 'reads.fastq.gz'),
                star_index=str(d / 'star'), transcript_info=str(d / 'tx.transcript_info.tsv'),
                transcript_fasta=str(d / 'tx.fa'))

    # 1. Nothing supplied: both are built, and the index is emitted as one directory.
    out, processes = run(d / 'build', base)
    assert processes.count('BOWTIE2_BUILD') == 1 and processes.count('SAMTOOLS_FAIDX') == 1, processes
    assert processes.count('PREMAP') == 2, processes
    assert 'FAI_USED: genome.fa.fai' in out
    # PREMAP task directories hold a staged link of the same name: keep the real one.
    [built_index] = [p for p in (d / 'build/work').glob('*/*/bowtie2') if not p.is_symlink()]
    assert built_index.is_dir() and len(list(built_index.glob('*.bt2'))) == 6
    assert premap_prefixes(d / 'build') == ['bowtie2/contaminants'] * 2
    [built_fai] = (d / 'build/work').glob('*/*/genome.fa.fai')
    print('PASS case 1: index and fai built')

    # 2. Both supplied, under other names: neither is rebuilt and premapping uses them.
    shutil.copytree(built_index, d / 'supplied_index')
    shutil.copy(built_fai, d / 'supplied.fai')
    out, processes = run(d / 'reuse', dict(base, bowtie2_index=str(d / 'supplied_index'), fai=str(d / 'supplied.fai')))
    assert 'BOWTIE2_BUILD' not in processes and 'SAMTOOLS_FAIDX' not in processes, processes
    assert processes.count('PREMAP') == 2, processes
    assert 'FAI_USED: supplied.fai' in out
    assert premap_prefixes(d / 'reuse') == ['supplied_index/contaminants'] * 2
    print('PASS case 2: supplied index and fai reused')

    # 3. A single index file instead of a directory is refused before any task runs.
    out, processes = run(d / 'bad', dict(base, bowtie2_index=str(built_index / 'contaminants.1.bt2')), expect_ok=False)
    assert '--bowtie2_index must be a directory' in out and not processes, processes
    print('PASS case 3: non-directory index refused')
