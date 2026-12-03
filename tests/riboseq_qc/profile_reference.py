#!/usr/bin/env python3
"""Add opt-in timing spans to an unchanged first-pass reference copy for profiling.

The source copy and its outputs are left intact. See BENCHMARKS.md.
"""
from pathlib import Path
import argparse
parser = argparse.ArgumentParser(description="Instrument the first-pass QC reference (a47a916) for stage profiling.")
parser.add_argument("reference", type=Path)
parser.add_argument("destination", type=Path)
args = parser.parse_args()
root = args.reference
args.destination.mkdir(parents=True, exist_ok=True)
s=(root/'riboseq_qc.R').read_text()
pre='''qc_event <- function(stage, event) {
  cat(sprintf("%.6f\\t%d\\t%s\\t%s\\n", as.numeric(Sys.time()), Sys.getpid(), stage, event),
      file = Sys.getenv("RIBOSEQ_QC_PROFILE"), append = TRUE)
}
qc_stage <- function(stage, expr) {
  qc_event(stage, "start")
  on.exit(qc_event(stage, "end"))
  force(expr)
}
'''
s=s.replace('# Script for QC analyses.',pre+'\n# Script for QC analyses.',1)
for package in ['tidyverse','Rsamtools','patchwork','data.table','optparse']:
    stmt='suppressPackageStartupMessages(library('+package+'))'
    s=s.replace(stmt,'qc_stage("load_'+package+'", '+stmt+')')
s=s.replace('chunk <- scanBam(handle, param = param)[[1]]','chunk <- qc_stage("bam_read", scanBam(handle, param = param)[[1]])')
s=s.replace('    bam.df <- data.frame(chunk) %>%','    bam.df <- qc_stage("annotation_join", { data.frame(chunk) %>%')
s=s.replace('      dplyr::rename(transcript_id = rname)\n    bam.df <- inner_join(bam.df, info.df,','      dplyr::rename(transcript_id = rname) -> bam.df\n    inner_join(bam.df, info.df,')
s=s.replace('                                   TRUE ~ "CDS"))\n    fwrite','                                   TRUE ~ "CDS")) })\n    qc_stage("tsv_write", fwrite')
s=s.replace('quote = "auto", nThread = threads)\n','quote = "auto", nThread = threads))\n')
s=s.replace('status <- system2("python3", args)','status <- qc_stage("python_total", system2("python3", args))')
s=s.replace('ggsave(paste0(actual_name, ".qc_results.pdf"), plot = fig, dpi = 300, height = 18, width = 12)','qc_stage("pdf", ggsave(paste0(actual_name, ".qc_results.pdf"), plot = fig, dpi = 300, height = 18, width = 12))')
(args.destination/'riboseq_qc.R').write_text(s)
s=(root/'riboseq_qc_tables.py').read_text()
s=s.replace('import argparse','''import time
from contextlib import contextmanager
@contextmanager
def stage(name):
    path = os.environ['RIBOSEQ_QC_PROFILE']
    def event(value):
        with open(path, 'a') as f:
            f.write('{:.6f}\\t{}\\t{}\\t{}\\n'.format(time.time(), os.getpid(), name, value))
    event('start')
    try: yield
    finally: event('end')

import argparse''')
s=s.replace('        with open(input_path,','        with stage("sqlite_ingest"), open(input_path,')
s=s.replace('        db.execute("CREATE INDEX','        with stage("sqlite_index"):\n            db.execute("CREATE INDEX')
s=s.replace('        db.execute("""CREATE TABLE useful AS','        with stage("sqlite_dedup"):\n            db.execute("""CREATE TABLE useful AS')
s=s.replace('            cursor = db.execute(query)','            with stage("aggregate_"+name):\n                cursor = db.execute(query)')
s=s.replace('            with open(output_dir / (name + ".tsv"),','                with open(output_dir / (name + ".tsv"),')
s=s.replace('                writer = csv.writer(handle','                    writer = csv.writer(handle').replace('                writer.writerow(column','                    writer.writerow(column').replace('                writer.writerows(cursor)','                    writer.writerows(cursor)')
(args.destination/'riboseq_qc_tables.py').write_text(s)
