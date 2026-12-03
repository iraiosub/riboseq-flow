"""Run with: python3 -m unittest discover -s tests/psite_qc"""
import csv
import gzip
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "psite_multiqc.py"


class PsiteQCTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.a = self.write_table("a.psite.tsv.gz", "sampleA", [
            (27, -26), (27, -25), (27, -1), (31, 0), (31, 0),
            (31, 1), (31, 2), (31, 40), (31, 41), (31, 60),
            (31, 100), (31, 101), (31, 125), (31, 126),
        ])
        self.b = self.write_table("b.psite.tsv", "sample<B>&", [(33, 200)])

    def write_table(self, filename, sample, sites):
        path = self.root / filename
        opener = gzip.open if filename.endswith(".gz") else open
        with opener(path, "wt") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample", "length", "psite_from_start", "psite_from_stop", "psite_region", "transcript"])
            for index, (length, start) in enumerate(sites):
                region = "5utr" if start < 0 else "cds" if start <= 100 else "3utr"
                writer.writerow([sample, length, start, start - 100, region, "tx" + str(index % 2)])
        return path

    def run_summary(self, *paths):
        subprocess.run([sys.executable, str(SCRIPT)] + [str(path) for path in paths],
                       cwd=str(self.root), check=True)

    def write_status(self, rows):
        directory = self.root / "filter_status"
        directory.mkdir(exist_ok=True)
        with (directory / "psite_filter_status.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample", "status", "reason", "retained_lengths"])
            writer.writerows(rows)
        return directory

    def read_plot(self, name):
        return json.loads((self.root / ("psite_" + name + "_mqc.json")).read_text())

    def test_region_and_frame_counts_and_retained_lengths(self):
        self.run_summary(self.b, self.a)
        regions = self.read_plot("regions")
        self.assertEqual(regions["data"]["sampleA"], {"5' UTR": 3, "CDS": 8, "3' UTR": 3})
        self.assertEqual(regions["data"]["sample<B>&"], {"5' UTR": 0, "CDS": 0, "3' UTR": 1})
        frames = self.read_plot("frames")["data"]
        self.assertEqual(frames["sampleA | 5' UTR"], {"Frame 0": 0, "Frame 1": 1, "Frame 2": 2})
        self.assertEqual(frames["sampleA | CDS"], {"Frame 0": 3, "Frame 1": 3, "Frame 2": 2})
        self.assertEqual(frames["sampleA | 3' UTR"], {"Frame 0": 1, "Frame 1": 0, "Frame 2": 2})
        self.assertNotIn("sample<B>& | CDS", frames)
        self.assertIn("<strong>sampleA</strong>: 27, 31 nt", regions["extra"])
        self.assertIn("<strong>sample&lt;B&gt;&amp;</strong>: 33 nt", regions["extra"])
        self.assertEqual(regions["parent_name"], "P-site QC")
        self.assertIn("riboWaltz", regions["section_href"])
        self.assertEqual(regions["categories"], {"5' UTR": {}, "CDS": {}, "3' UTR": {}})
        self.assertEqual(self.read_plot("frames")["categories"],
                         {"Frame 0": {}, "Frame 1": {}, "Frame 2": {}})

    def test_profile_boundaries_zero_filling_and_normalisation(self):
        self.run_summary(self.a, self.b)
        start = self.read_plot("start")["data"]
        stop = self.read_plot("stop")["data"]
        self.assertEqual(set(start), {"sampleA"})
        self.assertEqual(set(stop), {"sampleA"})
        start = {int(position): value for position, value in start["sampleA"].items()}
        stop = {int(position): value for position, value in stop["sampleA"].items()}
        self.assertEqual(set(start), set(range(-25, 41)))
        self.assertEqual(set(stop), set(range(-40, 26)))
        self.assertAlmostEqual(sum(start.values()), 1)
        self.assertAlmostEqual(sum(stop.values()), 1)
        self.assertAlmostEqual(start[0], 2 / 7)
        self.assertAlmostEqual(start[-25], 1 / 7)
        self.assertAlmostEqual(start[40], 1 / 7)
        self.assertEqual(start[4], 0)
        self.assertEqual(stop[-40], 0.25)
        self.assertEqual(stop[25], 0.25)

    def test_input_order_does_not_change_report_data(self):
        self.run_summary(self.a, self.b)
        first = {path.name: path.read_bytes() for path in self.root.glob("*_mqc.json")}
        self.run_summary(self.b, self.a)
        self.assertEqual(first, {path.name: path.read_bytes() for path in self.root.glob("*_mqc.json")})

    def test_no_p_sites_keeps_status_section(self):
        empty = self.write_table("empty.psite.tsv.gz", "empty", [])
        self.run_summary(empty)
        self.assertEqual([p.name for p in self.root.glob("*_mqc.json")], ["psite_status_mqc.json"])
        self.assertIn("P-site analysis skipped: no samples passed the filters.", self.read_plot("status")["data"])

    def test_no_input_files_keeps_status_section(self):
        self.run_summary()
        self.assertEqual([p.name for p in self.root.glob("*_mqc.json")], ["psite_status_mqc.json"])
        self.assertEqual(self.read_plot("status")["parent_id"], "psite_qc")

    def test_all_samples_excluded_are_reported_without_fake_plots(self):
        directory = self.write_status([
            ("sample<B>&", "skipped", "No read lengths passed the periodicity and length filters.", ""),
            ("no-start", "skipped", "No reads overlapping the start codon after filtering.", "28,29"),
            ("no-reads", "skipped", "No reads remained after import and transcript selection.", ""),
        ])
        self.run_summary("--filter-status-dir", directory)
        section = self.read_plot("status")
        self.assertEqual(section["plot_type"], "html")
        self.assertIn("P-site analysis skipped: no samples passed the filters.", section["data"])
        self.assertIn("sample&lt;B&gt;&amp;", section["data"])
        self.assertNotIn("sample<B>&", section["data"])
        self.assertIn("No read lengths passed", section["data"])
        self.assertIn("No reads overlapping the start codon", section["data"])
        self.assertIn("No reads remained after import", section["data"])
        self.assertIn("28, 29", section["data"])
        self.assertEqual(len(list(self.root.glob("*_mqc.json"))), 1)

    def test_mixed_outcomes_keep_plots_and_excluded_sample_reason(self):
        directory = self.write_status([
            ("sampleA", "passed", "", "27,31"),
            ("excluded", "skipped", "No read lengths passed the periodicity and length filters.", ""),
        ])
        self.run_summary("--filter-status-dir", directory, self.a)
        section = self.read_plot("status")["data"]
        self.assertIn("P-site analysis completed for 1 of 2 samples.", section)
        self.assertIn("excluded", section)
        self.assertIn("No read lengths passed", section)
        self.assertNotIn("no samples passed the filters", section)
        self.assertEqual(set(self.read_plot("regions")["data"]), {"sampleA"})

    def test_missing_tables_are_not_reported_as_filter_rejections(self):
        directory = self.write_status([("missing", "passed", "", "28")])
        result = subprocess.run([sys.executable, str(SCRIPT), "--filter-status-dir", str(directory)],
                                cwd=str(self.root), text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Missing P-site tables for samples passing filters: missing", result.stderr)
        self.assertEqual(list(self.root.glob("*_mqc.json")), [])

    def test_all_cds_mode_reports_scope_and_retained_lengths(self):
        self.run_summary(self.a)
        expected = self.read_plot("regions")["data"]
        self.run_summary("--transcripts", "all_cds", self.a)
        section = self.read_plot("regions")
        self.assertEqual(section["data"], expected)
        self.assertIn("All BAM-observed transcripts with an annotated CDS", section["extra"])
        self.assertIn("<strong>sampleA</strong>: 27, 31 nt</li>", section["extra"])
        self.assertNotIn("transcripts with retained P-sites", section["extra"])
        self.assertIn("transcript assignments", section["parent_description"])

    def test_implementation_is_visible_without_changing_scientific_data(self):
        self.run_summary(self.a)
        expected = {name: self.read_plot(name) for name in ("regions", "frames", "start", "stop")}
        self.run_summary("--implementation", "python", self.a)
        for name, original in expected.items():
            with self.subTest(section=name):
                actual = self.read_plot(name)
                self.assertIn("<strong>Implementation:</strong> R riboWaltz package", original["extra"])
                self.assertIn("Python reimplementation of the riboWaltz 1.2.0 method", actual["extra"])
                self.assertIn("R diagnostic PDFs", actual["extra"])
                self.assertEqual(actual["data"], original["data"])
                self.assertEqual(actual["pconfig"], original["pconfig"])


if __name__ == "__main__":
    unittest.main()
