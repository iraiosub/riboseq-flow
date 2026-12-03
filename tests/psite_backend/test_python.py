"""Run with: python3 -m unittest discover -s tests/psite_backend -p test_python.py"""
import csv
import gzip
import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd
import pysam

SCRIPT = Path(__file__).resolve().parents[2] / 'bin/identify_psites.py'
spec = importlib.util.spec_from_file_location('identify_psites', SCRIPT)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)


class PythonPsiteTest(unittest.TestCase):
    def test_workers_respect_task_allocation_and_affinity(self):
        with mock.patch.dict(os.environ, {'PSITE_THREADS': '3'}), \
             mock.patch.object(module.os, 'sched_getaffinity', return_value={0, 1}, create=True):
            self.assertEqual(module.worker_count(), 2)
        with mock.patch.dict(os.environ, {'PSITE_THREADS': '0'}):
            with self.assertRaises(ValueError):
                module.worker_count()

    def test_writer_preserves_identifiers_codon_bytes_and_r_numeric_format(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'table.tsv.gz'
            columns = {'transcript': (np.array(['0001', 'txB']), np.array([0, 1, 0])),
                       'psite': np.array([100000, 110000, 1200000]),
                       'p_site_codon': np.array([b'ATG', b'AAA', b'TAG']), 'sample': '007'}
            with mock.patch.object(module, 'NPROC', 2):
                module.write_tsv(str(path), columns, 3, dbl=('psite',), step=2)
            with gzip.open(path, 'rt') as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([r['transcript'] for r in rows], ['0001', 'txB', '0001'])
            self.assertEqual([r['psite'] for r in rows], ['1e+05', '110000', '1200000'])
            self.assertEqual([r['p_site_codon'] for r in rows], ['ATG', 'AAA', 'TAG'])
            self.assertEqual({r['sample'] for r in rows}, {'007'})

    def test_writer_supports_existing_python_37_and_pandas_13_signatures(self):
        original = pd.DataFrame.to_csv
        compress = gzip.compress
        def pandas_13(frame, sep=',', index=True, header=True):
            return original(frame, sep=sep, index=index, header=header)
        def gzip_37(data, compresslevel=9):
            return compress(data, compresslevel)
        with tempfile.TemporaryDirectory() as directory, \
             mock.patch.object(pd.DataFrame, 'to_csv', pandas_13), \
             mock.patch.object(gzip, 'compress', gzip_37):
            path = Path(directory) / 'table.tsv.gz'
            module.write_tsv(str(path), {'sample': np.array(['007'])}, 1)
            self.assertEqual(path.read_bytes()[4:8], b'\0' * 4)
            with gzip.open(path, 'rt') as handle:
                self.assertEqual(handle.read(), 'sample\n007\n')

    def make_bam(self, root, name, reference, read_name='read', empty=False):
        path = root / (name + '.bam')
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': reference, 'LN': 330}]}
        with pysam.AlignmentFile(str(path), 'wb', header=header) as handle:
            if not empty:
                read = pysam.AlignedSegment(handle.header)
                read.query_name = read_name
                read.flag = 0
                read.reference_id = 0
                read.reference_start = 47
                read.mapping_quality = 255
                read.cigarstring = '28M'
                read.query_sequence = 'A' * 28
                read.query_qualities = pysam.qualitystring_to_array('I' * 28)
                handle.write(read)
        return path

    def test_wrong_reference_fails_instead_of_silently_omitting_a_sample(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            bam = self.make_bam(root, 'unknown', 'wrong_tx')
            previous = Path.cwd()
            os.chdir(root)
            try:
                for workers in (1, 2):
                    with self.subTest(workers=workers), mock.patch.object(module, 'NPROC', workers):
                        with self.assertRaisesRegex(ValueError, 'transcript IDs not found'):
                            module.read_bam(str(bam), [False], False)
                self.assertFalse(list(root.glob('*.psite.bai')))
            finally:
                os.chdir(previous)

    def test_empty_bam_and_missing_read_names(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            empty = self.make_bam(root, 'empty', 'txP', empty=True)
            missing = self.make_bam(root, 'missing', 'txP', read_name='*')
            with mock.patch.object(module, 'NPROC', 1):
                self.assertEqual(len(module.read_bam(str(empty), [True], False)[1]), 0)
                with self.assertRaisesRegex(ValueError, 'require BAM read names'):
                    module.read_bam(str(missing), [True], True)


if __name__ == '__main__':
    unittest.main()
