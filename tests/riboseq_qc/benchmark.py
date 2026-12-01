#!/usr/bin/env python3
"""Measure fresh QC processes, process-tree RSS, stage traces and exact artifacts.

Example: python3 tests/riboseq_qc/benchmark.py --output /tmp/qc-bench \
  --script before=/tmp/before/riboseq_qc.R --script after=bin/riboseq_qc.R \
  --bam reads.bam --transcript-info info.tsv --before-dedup before.csv --repeat 3
No Python packages beyond the standard library are needed by the sampler.
"""
import argparse
import json
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import time


PDF_DATES = re.compile(rb"/(CreationDate|ModDate) \(D:[^)]*\)")


def artifacts(directory):
    result = {}
    for path in Path(directory).glob("sample*"):
        data = path.read_bytes()
        if path.suffix == ".pdf":
            data = PDF_DATES.sub(rb"/\1 (D:TIMESTAMP)", data)
        result[path.name] = data
    return result


def measure(command, directory, label, threads=3, profile=False, extra_env=None):
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    trace = directory / "profile.tsv"
    trace.write_text("")
    env = dict(os.environ, RIBOSEQ_QC_THREADS=str(threads),
               RIBOSEQ_QC_PROFILE=str(trace) if profile else "")
    if extra_env:
        env.update(extra_env)
    samples = []
    with (directory / "run.log").open("w") as log:
        start = time.time()
        process = subprocess.Popen(command, cwd=str(directory), env=env, stdout=log, stderr=log)
        while process.poll() is None:
            rows = subprocess.check_output(["ps", "-axo", "pid=,ppid=,rss="], universal_newlines=True)
            processes = [tuple(map(int, line.split())) for line in rows.splitlines()]
            children = {process.pid}
            while True:
                count = len(children)
                children.update(pid for pid, parent, rss in processes if parent in children)
                if len(children) == count:
                    break
            samples.append((time.time(), {pid: rss for pid, parent, rss in processes if pid in children}))
            time.sleep(0.075)
        elapsed = time.time() - start
    result = {"label": label, "returncode": process.returncode, "elapsed_s": elapsed,
              "peak_MiB": max(sum(rss.values()) for stamp, rss in samples) / 1024,
              "stages": {}}
    spans, opened = {}, {}
    for line in trace.read_text().splitlines():
        stamp, pid, name, event = line.split("\t")
        stamp, pid = float(stamp), int(pid)
        if event == "start":
            opened[pid, name] = stamp
        else:
            spans.setdefault(name, []).append((opened.pop((pid, name)), stamp, pid))
    all_spans = [span for ss in spans.values() for span in ss]
    for name, intervals in spans.items():
        matches = [(rss, pid) for a, b, pid in intervals for stamp, rss in samples if a <= stamp <= b]
        exclusive = 0
        for a, b, pid in intervals:
            nested = sorted((c, d) for c, d, child in all_spans
                            if child == pid and a <= c and d <= b and (a, b, pid) != (c, d, child))
            covered, end = 0, a
            for c, d in nested:
                covered += max(0, d - max(c, end))
                end = max(end, d)
            exclusive += b - a - covered
        # Very short stages can fall between samples; do not present zero as RSS.
        result["stages"][name] = {
            "inclusive_s": sum(b - a for a, b, pid in intervals), "exclusive_s": exclusive,
            "peak_process_MiB": max((rss.get(pid, 0) / 1024 for rss, pid in matches), default=None),
            "peak_tree_MiB": max((sum(rss.values()) / 1024 for rss, pid in matches), default=None)}
    (directory / "resources.json").write_text(json.dumps(result, indent=2) + "\n")
    print("{}: {:.2f} s, {:.1f} MiB, exit {}".format(label, elapsed, result["peak_MiB"], process.returncode), flush=True)
    if process.returncode:
        raise RuntimeError((directory / "run.log").read_text()[-4000:])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--script", action="append", required=True, help="LABEL=/path/to/script.R")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--transcript-info", type=Path, required=True)
    parser.add_argument("--before-dedup", type=Path, required=True)
    parser.add_argument("--expected-length", default="26:31")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    scripts = [(label, Path(path).resolve()) for label, path in (value.split("=", 1) for value in args.script)]
    results, expected = [], None
    for repetition in range(args.repeat):
        # Alternate order to reduce systematic cache/thermal/order bias.
        for label, script in scripts if repetition % 2 == 0 else reversed(scripts):
            directory = args.output / (label + "-" + str(repetition + 1))
            command = ["Rscript", str(script), "-b", str(args.bam.resolve()),
                       "-t", str(args.transcript_info.resolve()), "-o", "sample",
                       "--before_dedup", str(args.before_dedup.resolve()), "--expected_length", args.expected_length]
            # Reference snapshots must use their own helper even if the caller
            # already has the production bin/ on PATH (as Nextflow does).
            extra_env = None
            helper = script.with_name("riboseq_qc_tables.py")
            if helper.exists():
                directory.mkdir(parents=True, exist_ok=True)
                local_helper = directory / helper.name
                shutil.copyfile(str(helper), str(local_helper))
                local_helper.chmod(0o700)
                extra_env = {"PATH": str(directory.resolve()) + os.pathsep + os.environ["PATH"]}
            result = measure(command, directory, label, args.threads, args.profile, extra_env)
            produced = artifacts(directory)
            if expected is None:
                expected = produced
            assert len(produced) == 10 and produced.keys() == expected.keys(), "Output set changed"
            for name, data in expected.items():
                assert produced[name] == data, "{}: {} changed".format(label, name)
            result["artifacts_identical"] = True
            results.append(result)
    summary = {}
    for label, script in scripts:
        rows = [row for row in results if row["label"] == label]
        summary[label] = {"median_s": statistics.median(row["elapsed_s"] for row in rows),
                          "median_peak_MiB": statistics.median(row["peak_MiB"] for row in rows),
                          "max_peak_MiB": max(row["peak_MiB"] for row in rows)}
    report = {"platform": platform.platform(), "python": platform.python_version(),
              "threads": args.threads, "sampling_interval_s": 0.075,
              "summary": summary, "runs": results}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
