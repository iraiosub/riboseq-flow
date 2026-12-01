#!/usr/bin/env python3
"""Disk-backed reduction of the compact alignments emitted by riboseq_qc.R.

Only Python's standard library is needed (including in the existing QC image).
The database, sort files and intermediate tables live in a temporary task directory.
"""

import argparse
import csv
import locale
import os
from pathlib import Path
import sqlite3


def number(value):
    if not value:
        return None
    try:
        return int(value)
    except ValueError:
        return float(value)


def reduce_tables(input_path, output_dir, threads=1, collate=None):
    output_dir = Path(output_dir).resolve()
    # SQLite also uses this directory for external sorts. Set it before opening
    # the connection, rather than using the deprecated temp_store_directory.
    os.environ["SQLITE_TMPDIR"] = str(output_dir)
    db = sqlite3.connect(str(output_dir / "alignments.sqlite"))
    try:
        db.execute("PRAGMA journal_mode = OFF")
        db.execute("PRAGMA synchronous = OFF")
        db.execute("PRAGMA temp_store = FILE")
        db.execute("PRAGMA cache_size = -16384")
        db.execute("PRAGMA mmap_size = 0")
        # SQLite can parallelize external sorting when built with worker support.
        db.execute("PRAGMA threads = {}".format(max(0, threads - 1)))
        if collate:
            locale.setlocale(locale.LC_COLLATE, collate)
            db.create_collation("R_ORDER", locale.strcoll)
        order_collation = "R_ORDER" if collate else "BINARY"
        db.execute("""CREATE TABLE alignments (
            qname TEXT, cds_length NUMERIC, rl INTEGER,
            distance_from_start NUMERIC, distance_from_end NUMERIC,
            frame NUMERIC, region TEXT)""")
        with open(input_path, newline="", encoding="utf-8") as handle:
            rows = csv.reader(handle, delimiter="\t")
            # executemany consumes the iterator; no list of reads is retained.
            db.executemany("INSERT INTO alignments VALUES (?, ?, ?, ?, ?, ?, ?)",
                           ((row[0], *(number(v) for v in row[1:6]), row[6])
                            for row in rows))
        db.commit()
        # The implicit rowid suffix breaks equal-CDS ties in BAM/join order.
        db.execute("CREATE INDEX by_read ON alignments(qname, cds_length DESC)")
        db.execute("""CREATE TABLE useful AS
            SELECT a.rl, a.distance_from_start, a.distance_from_end,
                   a.frame, a.region
            FROM (SELECT qname, COUNT(*) AS copies
                  FROM alignments GROUP BY qname) AS names
            JOIN alignments AS a ON a.rowid = (
                SELECT candidate.rowid FROM alignments AS candidate
                WHERE candidate.qname = names.qname
                ORDER BY candidate.cds_length DESC, candidate.rowid LIMIT 1)
            ORDER BY names.copies > 1,
                     CASE WHEN names.copies = 1 THEN a.rowid END,
                     CASE WHEN names.copies > 1 THEN a.qname END COLLATE {}
        """.format(order_collation))
        db.commit()
        # Preserve first-appearance order from keep_unique_reads() for the three
        # QC tables. Their order also affects raster rendering and TSV columns.
        queries = {
            "frame": """SELECT frame, rl AS read_length, COUNT(*) AS n
                        FROM useful GROUP BY frame, rl ORDER BY MIN(rowid)""",
            "start_dist": """SELECT rl, distance_from_start, COUNT(*) AS n
                        FROM useful GROUP BY rl, distance_from_start
                        ORDER BY MIN(rowid)""",
            "end_dist": """SELECT rl, distance_from_end, COUNT(*) AS n
                        FROM useful GROUP BY rl, distance_from_end
                        ORDER BY MIN(rowid)""",
            "length": """SELECT rl, COUNT(*) AS number_of_reads FROM useful
                         GROUP BY rl ORDER BY rl IS NULL, rl""",
            "region": """SELECT region, COUNT(*) AS region_counts FROM useful
                         GROUP BY region ORDER BY region""",
        }
        for name, query in queries.items():
            cursor = db.execute(query)
            with open(output_dir / (name + ".tsv"), "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(column[0] for column in cursor.description)
                writer.writerows(cursor)
    finally:
        db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output_dir")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--collate")
    args = parser.parse_args()
    reduce_tables(args.input, args.output_dir, args.threads, args.collate)


if __name__ == "__main__":
    main()
