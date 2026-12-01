# `--cutadapt_first` regression

Run `python3 tests/cutadapt_first/run_test.py [--profile docker|singularity] [nextflow command ...]`
(default: `nextflow` on the PATH, with `cutadapt` and `umi_tools` on the PATH too
unless a container profile is given).

The test imports the production `PREPROCESS_READS` subworkflow and runs the real
cutadapt and UMI-tools on seven synthetic reads with a 4 nt UMI on each side of
the insert, followed by the 3' adapter: a full adapter, one with a sequencing
error, a 5 nt partial adapter, inserts either side of the length cut-off, a read
of UMIs only and a read of adapter only. It checks that:

1. the default order is unchanged (`UMITOOLS_EXTRACT`, then `CUTADAPT`), and that
   the adapter-anchored pattern it needs loses the reads with an adapter error or
   a partial adapter;
2. with `--cutadapt_first` the order is adapter trimming (`CUTADAPT_TRIM`),
   `UMITOOLS_EXTRACT`, then quality trimming, cutting and length filtering
   (`CUTADAPT_CUT_FILTER`); a pattern anchored to the trimmed read end keeps
   every read with an insert, both UMIs end up in the read name, and the logs and
   FASTQ handed to read tracking and Ribocutter are in place;
3. `--cut_end` still acts after UMI extraction, and length filtering last;
4. a 5' UMI given as a string pattern works in this order, with reads left shorter
   than the UMI dropped before UMI-tools sees them (it fails on them otherwise);
5. `--cutadapt_first` with `--skip_trimming` warns and takes the default path;
6. a read with no adapter keeps its last bases as the 3' UMI with
   `--cutadapt_first`, is removed by `--discard_untrimmed` in either order, and
   `--discard_untrimmed` without an adapter sequence is refused;
7. a 3 nt 5' UMI followed by `cut_end 1` retains all three UMI bases and removes
   the fourth base in the default, adapter-first and fixed-length Cutadapt routes;
8. low-quality 3' UMIs stay intact, low-quality insert ends are trimmed after
   extraction, quality trimming precedes an extra negative `cut_end`, and the
   quality-trimmed, UMI-free reads reach the Ribocutter channel.

It does not cover the steps downstream of preprocessing. No extra test helper
or pipeline parameter is needed for these checks.
