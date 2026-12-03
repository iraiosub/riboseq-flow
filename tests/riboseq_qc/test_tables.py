"""Run with: python3 -m unittest discover -s tests/riboseq_qc"""
import csv
import importlib.util
from pathlib import Path
import random
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "riboseq_qc_tables.py"
spec = importlib.util.spec_from_file_location("qc_tables", str(SCRIPT))
qc_tables = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qc_tables)


class TablesTest(unittest.TestCase):
    def run_tables(self, rows, threads=1, collate=None, **options):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            input_path = root / "alignments.tsv"
            with input_path.open("w", newline="") as handle:
                csv.writer(handle, delimiter="\t").writerows(rows)
            qc_tables.reduce_tables(input_path, root, threads, collate, **options)
            tables = {}
            for name in ("frame", "start_dist", "end_dist", "length", "region"):
                with (root / (name + ".tsv")).open(newline="") as handle:
                    tables[name] = list(csv.reader(handle, delimiter="\t"))
            return tables

    def oracle(self, rows):
        by_name = {}
        for index, row in enumerate(rows):
            by_name.setdefault(row[0], []).append((index, row))
        singletons, duplicates = [], []
        for name, mappings in by_name.items():
            # Missing CDS lengths sort last; equal CDS lengths keep the first.
            chosen = max(mappings, key=lambda pair: (
                pair[1][1] if pair[1][1] != "" else float("-inf"), -pair[0]))
            if len(mappings) == 1:
                singletons.append(chosen)
            else:
                duplicates.append(chosen)
        selected = [row for _, row in sorted(singletons)]
        selected += [row for _, row in sorted(duplicates, key=lambda pair: pair[1][0])]
        tables = {}
        groups = {
            "frame": ((5, 2), ["frame", "read_length", "n"]),
            "start_dist": ((2, 3), ["rl", "distance_from_start", "n"]),
            "end_dist": ((2, 4), ["rl", "distance_from_end", "n"]),
            "length": ((2,), ["rl", "number_of_reads"]),
            "region": ((6,), ["region", "region_counts"]),
        }
        for name, (columns, header) in groups.items():
            counts = {}
            for row in selected:
                key = tuple(row[column] for column in columns)
                counts[key] = counts.get(key, 0) + 1
            keys = sorted(counts) if name in ("length", "region") else counts
            tables[name] = [header] + [[*(str(value) for value in key), str(counts[key])]
                                       for key in keys]
        return tables

    def test_ties_missing_values_first_appearance_and_thread_counts(self):
        rows = [
            ('"quoted"', 100, 28, -1, -101, 2, "5UTR"),
            ("0001", 200, 29, 0, -200, 0, "CDS"),
            ("A", "", 30, 7, "", 1, "CDS"),
            ("same", 460, 31, 400, -60, 1, "CDS"),
            ("same", 460, 28, -50, -510, 1, "5UTR"),
            ("A", "", 28, 2, "", 2, "CDS"),
            ("0001", 500, 30, 600, 100, 0, "3UTR"),
            ("numeric", "", 28, "", "", "", "CDS"),
            ("numeric", 20, 33, 0, -20, 0, "CDS"),
        ]
        expected = self.oracle(rows)
        for threads in (1, 3):
            self.assertEqual(self.run_tables(rows, threads), expected)
        self.assertEqual(self.run_tables(rows, 2, "C"), expected)

    def test_randomized_multimappers(self):
        rng = random.Random(912)
        rows = []
        for _ in range(20000):
            start = rng.randrange(-150, 400)
            cds_length = rng.choice(["", 100, 200, 200, 900])
            rows.append(("q" + str(rng.randrange(12000)), cds_length,
                         rng.randrange(18, 40), start, start - 900, start % 3,
                         "5UTR" if start < 0 else "CDS"))
        self.assertEqual(self.run_tables(rows, 3), self.oracle(rows))

    def test_spills_preserve_missing_keys_counts_and_first_order(self):
        rows = [("read" + str(i), 100, 28 + i % 3,
                 "" if i % 7 == 0 else i - 100, i - 200,
                 "" if i % 7 == 0 else (i - 100) % 3, "CDS")
                for i in range(450)]
        rows += [("again" + str(i), 100, 28, 0, -100, 0, "CDS") for i in range(70)]
        for limit in (1, 17, 100):
            self.assertEqual(self.run_tables(rows, group_limit=limit, signature_limit=11),
                             self.oracle(rows))

    def test_hexadecimal_doubles_preserve_close_cds_ties(self):
        rows = [("tie", "0x1.0000000000001p+0", 28, -1, -100, 2, "5UTR"),
                ("tie", "0x1.0000000000002p+0", 29, 0, -100, 0, "CDS")]
        expected = self.oracle([("tie", 1.0, 29, 0, -100, 0, "CDS")])
        self.assertEqual(self.run_tables(rows), expected)

    def test_nan_groups_remain_distinct_from_na_across_spills(self):
        rows = [("read" + str(i), 100, 28, "NaN" if i % 2 else "", -100,
                 "NaN" if i % 2 else "", "CDS") for i in range(40)]
        self.assertEqual(self.run_tables(rows, group_limit=2, signature_limit=1), self.oracle(rows))

    def test_empty_input_has_all_headers(self):
        self.assertEqual(self.run_tables([]), self.oracle([]))


if __name__ == "__main__":
    unittest.main()
