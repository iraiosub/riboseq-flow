#!/usr/bin/env python3
"""Compare all QC artifacts against an unchanged copy of the original R script."""
import argparse
from itertools import product
from pathlib import Path
import re
import subprocess
import tempfile


CURRENT = Path(__file__).resolve().parents[2] / "bin" / "riboseq_qc.R"


def compare(baseline, bam, info, before, expected_length, premap=None, dedup=None):
    with tempfile.TemporaryDirectory(prefix="qc outputs ") as directory:
        root = Path(directory)
        for use_premap, use_dedup in product((False, True) if premap else (False,),
                                            (False, True) if dedup else (False,)):
            case = "premap_{}_dedup_{}".format(use_premap, use_dedup)
            outputs = []
            for label, script in (("baseline", baseline), ("current", CURRENT)):
                out = root / (case + "_" + label)
                out.mkdir()
                command = ["Rscript", str(script), "-b", str(bam), "-t", str(info),
                           "-o", "sample", "--before_dedup", str(before),
                           "--expected_length", expected_length]
                if use_premap:
                    command.extend(("--after_premap", str(premap)))
                if use_dedup:
                    command.extend(("--after_dedup", str(dedup)))
                result = subprocess.run(command, cwd=str(out), stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT)
                if result.returncode:
                    raise RuntimeError(result.stdout.decode(errors="replace"))
                artifacts = {}
                for path in out.glob("sample*"):
                    data = path.read_bytes()
                    if path.suffix == ".pdf":
                        # R's PDF device stamps the wall clock on every run.
                        data = re.sub(rb"/(CreationDate|ModDate) \(D:[^)]*\)",
                                      rb"/\1 (D:TIMESTAMP)", data)
                    artifacts[path.name] = data
                outputs.append(artifacts)
            assert outputs[0], "Baseline generated no artifacts"
            assert outputs[0].keys() == outputs[1].keys(), "Output filenames differ"
            for name, data in outputs[0].items():
                assert data == outputs[1][name], "{}: {} differs".format(case, name)
            print("{}: {} artifacts match (only PDF timestamps excluded)".format(
                case, len(outputs[0])), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--transcript_info", type=Path, required=True)
    parser.add_argument("--before_dedup", type=Path, required=True)
    parser.add_argument("--after_premap", type=Path)
    parser.add_argument("--after_dedup", type=Path)
    parser.add_argument("--expected_length", required=True)
    args = parser.parse_args()
    compare(args.baseline.resolve(), args.bam.resolve(), args.transcript_info.resolve(),
            args.before_dedup.resolve(), args.expected_length,
            args.after_premap.resolve() if args.after_premap else None,
            args.after_dedup.resolve() if args.after_dedup else None)


if __name__ == "__main__":
    main()
