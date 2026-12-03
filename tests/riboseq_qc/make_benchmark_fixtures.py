#!/usr/bin/env python3
"""Build deterministic unique, distant-multimapper and high-diversity QC fixtures.

Run outside measured processes: python3 tests/riboseq_qc/make_benchmark_fixtures.py /tmp/qc-inputs
pysam is required; it is already a dependency of the pipeline's QC image.
"""
import argparse
import csv
from pathlib import Path
import pysam


def make_fixture(root, kind, count):
    root.mkdir(parents=True, exist_ok=True)
    path = root / "reads.bam"
    if path.exists():
        raise FileExistsError("Refusing to replace " + str(path))
    names = ("txA", "txB") if kind == "multimap" else ("tx",)
    header = {"HD": {"VN": "1.6"},
              "SQ": [{"SN": name, "LN": count + 1000 if kind == "diverse" else 2000} for name in names]}
    if kind != "unique":
        header["HD"]["SO"] = "coordinate"
    with pysam.AlignmentFile(str(path), "wb", header=header) as output:
        read = pysam.AlignedSegment(output.header)
        read.flag = 0
        read.mapping_quality = 255
        read.query_sequence = "A" * 28
        read.query_qualities = pysam.qualitystring_to_array("I" * 28)
        read.cigarstring = "28M"
        for ref in range(len(names)):
            read.reference_id = ref
            if kind == "multimap":
                indexes = (i for pos in range(600) for i in range(pos, count // 2, 600))
            else:
                indexes = range(1, count + 1) if kind == "unique" else range(count)
            for i in indexes:
                read.query_name = "read" + str(i)
                read.reference_start = i if kind == "diverse" else 100 + i % 600
                output.write(read)
    if kind != "unique":
        pysam.index(str(path))
    with (root / "info.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("transcript_id", "cds_start", "cds_end", "cds_length"))
        for ref, name in enumerate(names):
            start = count // 2 + 1 if kind == "diverse" else 101 if ref == 0 else 81
            end = start + 799 if kind == "diverse" else 900 if ref == 0 else 1200
            writer.writerow((name, start, end, end - start))
    with (root / "before.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("length", "n", "n_bam"))
        writer.writerows((length, 100000, 50000) for length in range(20, 41))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reads", type=int, default=1000000)
    args = parser.parse_args()
    if args.reads <= 0 or args.reads % 2:
        parser.error("--reads must be positive and even")
    for kind in ("unique", "multimap", "diverse"):
        make_fixture(args.directory / kind, kind, args.reads)


if __name__ == "__main__":
    main()
