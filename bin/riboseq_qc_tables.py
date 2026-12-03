#!/usr/bin/env python3
"""Bounded-memory read selection and QC counting for riboseq_qc.R."""

import argparse
import csv
from contextlib import contextmanager
from itertools import islice
import locale
import math
import os
from pathlib import Path
import sqlite3
import struct
import sys
import time


# R's NA_integer_ bit pattern cannot be a non-missing R integer coordinate.
NA_INTEGER = -2147483648
PACKED = struct.Struct("<iiiB")
REGIONS = ("CDS", "5UTR", "3UTR")
TABLES = ("frame", "start_dist", "end_dist", "length", "region")
HEADERS = (("frame", "read_length", "n"), ("rl", "distance_from_start", "n"),
           ("rl", "distance_from_end", "n"), ("rl", "number_of_reads"),
           ("region", "region_counts"))
# A BLOB sentinel cannot collide with a numeric coordinate or a region string.
NA_KEY = b""
NAN_KEY = b"NaN"


@contextmanager
def stage(name):
    """Optional diagnostic trace; scientific outputs and the R CLI are unchanged."""
    path = os.environ.get("RIBOSEQ_QC_PROFILE")
    def event(action):
        with open(path, "a") as handle:
            handle.write("{:.6f}\t{}\t{}\t{}\n".format(time.time(), os.getpid(), name, action))
    if path:
        event("start")
    try:
        yield
    finally:
        if path:
            event("end")


def number(value):
    if not value:
        return None
    if value in ("TRUE", "FALSE"):
        return int(value == "TRUE")
    if "0x" in value.lower():
        return float.fromhex(value)
    try:
        return int(value)
    except ValueError:
        return float(value)


def compact_records(path):
    # Keep payloads encoded until after QNAME selection. Repeated positional
    # signatures are parsed once, rather than parsing five fields per alignment.
    handle = sys.stdin if str(path) == "-" else open(path, newline="", encoding="utf-8")
    try:
        for row in csv.reader(handle, delimiter="\t"):
            yield row[0], number(row[1]), "\t".join(row[2:]).encode("utf-8")
    finally:
        if handle is not sys.stdin:
            handle.close()


def profiled_batches(iterator, name):
    """Separate reader/preparation timings without per-record clock calls."""
    while True:
        with stage(name):
            batch = list(islice(iterator, 8192))
        if not batch:
            break
        yield from batch


def prepare_reads(reads, by_reference):
    for read in reads:
        # Rsamtools sets strand to NA for unmapped reads. Secondary and
        # supplementary alignments otherwise participate in the selection.
        if read.flag & 20:
            continue
        matches = by_reference[read.reference_id] if read.reference_id >= 0 else ()
        if not matches:
            continue
        pos = read.reference_start + 1  # Rsamtools positions are one-based.
        length = read.query_length     # Stored SEQ length, not CIGAR width.
        name = read.query_name or "*"
        for start, end, cds_length in matches:
            ds = pos - start if start is not None else NA_INTEGER
            de = pos - end if end is not None else NA_INTEGER
            region = 1 if start is not None and pos < start else 2 if end is not None and pos > end else 0
            # Match R's integer subtraction, including overflow to NA.
            if not NA_INTEGER < ds <= 2147483647:
                ds = NA_INTEGER
            if not NA_INTEGER < de <= 2147483647:
                de = NA_INTEGER
            yield name, cds_length, PACKED.pack(length, ds, de, region)


def bam_records(path, annotation, threads):
    """Fast path for integer annotations whose only BAM join key is transcript_id.

    R performs the schema/type checks and canonical annotation parsing. Other
    natural joins use the R reader and compact_records(), preserving R coercions.
    pysam is already a dependency of the image's mapping-length-analysis package.
    """
    import pysam

    by_name = {}
    with open(annotation, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_name.setdefault(row["transcript_id"], []).append(tuple(
                number(row[column]) for column in ("cds_start", "cds_end", "cds_length")))
    with pysam.AlignmentFile(str(path), "rb", threads=max(1, threads - 1)) as bam:
        by_reference = [by_name.get(name, ()) for name in bam.references]
        reads = bam.fetch(until_eof=True)
        if os.environ.get("RIBOSEQ_QC_PROFILE"):
            reads = profiled_batches(reads, "bam_read")
            yield from profiled_batches(prepare_reads(reads, by_reference), "bam_prepare")
        else:
            yield from prepare_reads(reads, by_reference)


def decode_payload(payload, packed):
    if packed:
        length, ds, de, region = PACKED.unpack(payload)
        ds = None if ds == NA_INTEGER else ds
        de = None if de == NA_INTEGER else de
        return length, ds, de, None if ds is None else ds % 3, REGIONS[region]
    fields = payload.decode("utf-8").split("\t")
    # dplyr groups NaN separately from NA. A stable sentinel also works across
    # cache flushes, unlike Python NaN keys, which do not compare equal.
    if b"NaN" in payload or b"nan" in payload:
        values = (number(value) for value in fields[:4])
        return (*(NAN_KEY if value != value else value for value in values), fields[4])
    return (*map(number, fields[:4]), fields[4])


def output_value(value):
    if value == NA_KEY:
        return None
    if value == NAN_KEY:
        return "NaN"
    if isinstance(value, float) and math.isinf(value):
        return "Inf" if value > 0 else "-Inf"
    return value


class Counts:
    """Count five tables in one read pass, spilling distinct groups to SQLite.

    A small signature cache makes common profiles cheap. Both caches have fixed
    cardinality limits; high-diversity data spill full distributions to disk.
    First occurrence ordinals survive every flush, including missing-value keys.
    """
    def __init__(self, db, packed=False, group_limit=65536, signature_limit=8192):
        self.db = db
        self.packed = packed
        self.group_limit = group_limit
        self.signature_limit = signature_limit
        self.groups = 0
        self.maps = [{} for _ in TABLES]
        self.signatures = {}
        self.spilled = False
        self.special_values = False

    def flush_groups(self):
        if not self.spilled:
            self.db.execute("""CREATE TABLE counts (
                t INTEGER, k1, k2, n INTEGER, first_seen INTEGER,
                PRIMARY KEY(t, k1, k2)) WITHOUT ROWID""")
            self.spilled = True
        for table, counts in enumerate(self.maps):
            self.db.executemany("""INSERT INTO counts VALUES (?, ?, ?, ?, ?)
                ON CONFLICT(t, k1, k2) DO UPDATE SET n = n + excluded.n,
                first_seen = MIN(first_seen, excluded.first_seen)""",
                ((table, NA_KEY if key[0] is None else key[0],
                  NA_KEY if key[1] is None else key[1], value[0], value[1])
                 for key, value in counts.items()))
            counts.clear()
        self.groups = 0

    def flush_signatures(self):
        for payload, (count, first) in self.signatures.items():
            if not self.packed and not self.special_values:
                self.special_values = any(token in payload for token in (b"NaN", b"nan", b"Inf", b"inf"))
            length, ds, de, frame, region = decode_payload(payload, self.packed)
            keys = ((frame, length), (length, ds), (length, de), (length, ""), (region, ""))
            for counts, key in zip(self.maps, keys):
                entry = counts.get(key)
                if entry is None:
                    counts[key] = [count, first]
                    self.groups += 1
                else:
                    entry[0] += count
                if self.groups >= self.group_limit:
                    self.flush_groups()
        self.signatures.clear()

    def consume(self, rows):
        for first, (payload,) in enumerate(rows):
            entry = self.signatures.get(payload)
            if entry is None:
                self.signatures[payload] = [1, first]
                if len(self.signatures) >= self.signature_limit:
                    self.flush_signatures()
            else:
                entry[0] += 1
        self.flush_signatures()

    def write(self, output_dir):
        if self.spilled:
            self.flush_groups()
        for table, name in enumerate(TABLES):
            if self.spilled:
                order = "first_seen" if table < 3 else "k1 = X'', k1"
                rows = self.db.execute("SELECT k1, k2, n FROM counts WHERE t = ? ORDER BY " + order, (table,))
                rows = ((None if a == NA_KEY else a, None if b == NA_KEY else b, n) for a, b, n in rows)
            else:
                items = self.maps[table].items()
                if table >= 3:
                    items = sorted(items, key=lambda item: (
                        2 if item[0][0] is None else 1 if item[0][0] == NAN_KEY else 0,
                        0 if item[0][0] in (None, NAN_KEY) else item[0][0]))
                rows = ((key[0], key[1], value[0]) for key, value in items)
            with open(output_dir / (name + ".tsv"), "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(HEADERS[table])
                if self.special_values:
                    writer.writerows(tuple(output_value(value) for value in ((a, b, n) if table < 3 else (a, n)))
                                     for a, b, n in rows)
                else:
                    writer.writerows((a, b, n) if table < 3 else (a, n) for a, b, n in rows)


def reduce_tables(input_path, output_dir, threads=1, collate=None, bam_path=None,
                  group_limit=65536, signature_limit=8192):
    output_dir = Path(output_dir).resolve()
    os.environ["SQLITE_TMPDIR"] = str(output_dir)
    db = sqlite3.connect(str(output_dir / "alignments.sqlite"))
    try:
        for pragma in ("journal_mode = OFF", "synchronous = OFF", "temp_store = FILE",
                       "cache_size = -16384", "mmap_size = 0", "threads = {}".format(max(0, threads - 1))):
            db.execute("PRAGMA " + pragma)
        if collate:
            locale.setlocale(locale.LC_COLLATE, collate)
            db.create_collation("R_ORDER", locale.strcoll)
        order_collation = "R_ORDER" if collate else "BINARY"
        db.execute("""CREATE TABLE best (
            qname TEXT PRIMARY KEY, cds_length NUMERIC, payload BLOB,
            copies INTEGER, first_seen INTEGER) WITHOUT ROWID""")
        better = "((best.cds_length IS NULL AND excluded.cds_length IS NOT NULL) OR excluded.cds_length > best.cds_length)"
        insert = """INSERT INTO best VALUES (?, ?, ?, 1, ?)
            ON CONFLICT(qname) DO UPDATE SET copies = best.copies + 1,
            cds_length = CASE WHEN {better} THEN excluded.cds_length ELSE best.cds_length END,
            payload = CASE WHEN {better} THEN excluded.payload ELSE best.payload END""".format(better=better)
        records = bam_records(bam_path, input_path, threads) if bam_path is not None else compact_records(input_path)
        with stage("sqlite_ingest_upsert"):
            db.executemany(insert, ((*row, first) for first, row in enumerate(records)))
            db.commit()
        # Singletons keep BAM/join order; multimappers follow R's grouped-QNAME
        # collation. No secondary index or second alignment table is needed.
        with stage("sqlite_selection_order"):
            rows = db.execute("""SELECT payload FROM best ORDER BY copies > 1,
                CASE WHEN copies = 1 THEN first_seen END,
                CASE WHEN copies > 1 THEN qname END COLLATE {}""".format(order_collation))
        with stage("aggregate_all"):
            counts = Counts(db, bam_path is not None, group_limit, signature_limit)
            counts.consume(rows)
            counts.write(output_dir)
    finally:
        db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Compact TSV, '-' for stdin, or canonical annotation with --bam")
    parser.add_argument("output_dir")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--collate")
    parser.add_argument("--bam")
    args = parser.parse_args()
    if args.bam:
        try:
            import pysam
        except ImportError:
            sys.exit(69)
    reduce_tables(args.input, args.output_dir, args.threads, args.collate, args.bam)


if __name__ == "__main__":
    main()
