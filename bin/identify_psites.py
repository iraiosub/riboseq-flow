#!/usr/bin/env python3
"""Python implementation of the riboWaltz 1.2.0 calculations: same arguments and tables.

    identify_psites.py BAM[,BAM..] GTF GENOME_FASTA LENGTH_RANGE PERIODICITY METHOD EXCLUDE_START EXCLUDE_STOP \
                       TRANSCRIPT_INFO PER_SAMPLE KEEP_READ_NAMES [PSITE_TRANSCRIPTS [SAMPLE_NAME]]

Writes psite_offset.tsv.gz, <sample>.psite.tsv.gz, codon_coverage_rpf.tsv.gz, codon_coverage_psite.tsv.gz,
cds_coverage_psite.tsv.gz and cds_plus<S>nt_minus<E>nt_coverage_psite.tsv.gz, with the same columns, row order and
number formatting as the R script, so MERGE_PSITE_TABLES, GET_PSITE_TRACKS, SUMMARISE_PSITE_QC and RUST_QC see the
same input. The pipeline generates the original riboWaltz PDFs in a separate R QC task.
PSITE_THREADS limits workers (default 1). PSITE_QC_DIR=<dir> also writes small plot inputs there (reads near start /
stop codons, and per-length, frame, region and codon counts) so that task, plot_psite_qc.R, can draw every riboWaltz
plot with riboWaltz's own functions without reading the BAM again.
Needs pysam, numpy and pandas. Algorithm reference: Lauria et al. (2018),
https://doi.org/10.1371/journal.pcbi.1006169 and
https://github.com/LabTranslationalArchitectomics/riboWaltz/tree/v1.2.0 .
Every step below names the riboWaltz / R code it copies.
Where riboWaltz 1.2.0 under R 4.2 would stop with an error (tied best offsets, an NA in an `if`, a codon past
the transcript end), this script stops too.
"""
import csv, gzip, io, json, math, multiprocessing as mp, os, platform, re, sys, time
from array import array

for variable in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "R_DATATABLE_NUM_THREADS"):
    os.environ.setdefault(variable, "1")
import numpy as np, pandas as pd, pysam


def worker_count():
    allocated = int(os.environ.get("PSITE_THREADS", "1"))
    if allocated < 1:
        raise ValueError("PSITE_THREADS must be a positive integer")
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    return min(allocated, available)


NPROC = worker_count()
REGIONS = np.array(["5utr", "cds", "3utr", ""])  # "" = NA, which fwrite writes as an empty field


def rint(n):
    """a whole number held by R as a double, as fwrite / as.character write it: scientific when shorter
    (R's scipen = 0 rule), e.g. 100000 -> 1e+05, but 110000 and 1200000 stay fixed."""
    fixed = str(n)
    digits = str(abs(n)).rstrip("0")
    if not digits: return fixed
    sci = ("-" if n < 0 else "") + digits[0] + ("." + digits[1:] if len(digits) > 1 else "") + f"e+{len(str(abs(n))) - 1:02d}"
    return sci if len(sci) < len(fixed) else fixed


def rint_vec(a):
    """rint() over an integer array; only |n| >= 100000 ending in 0 can come out scientific."""
    out = a.astype(str)
    m = (np.abs(a) >= 100000) & (a % 10 == 0)
    if m.any():
        out = out.astype(object); out[m] = [rint(int(x)) for x in a[m]]
    return out


def fnum(x):
    """a number as R's fwrite / paste0 writes a double: 28 not 28.0, 12.345, 1e+05, empty for NA."""
    if x is None or (isinstance(x, float) and math.isnan(x)): return ""
    x = float(x)
    return rint(int(x)) if x.is_integer() else repr(x)


T0 = time.time()

def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", file=sys.stderr, flush=True)


# ---------- gzip TSV writer: pandas to_csv in parallel chunks, one gzip member per chunk (like fwrite) ----------
_COLS, _DBL = None, set()

def _chunk(job):
    a, b, header = job
    d = {}
    for k, v in _COLS.items():
        if isinstance(v, tuple): v = v[0][v[1][a:b]]           # (lookup table, codes)
        elif isinstance(v, np.ndarray): v = v[a:b]
        if isinstance(v, np.ndarray) and v.dtype.kind == "S": v = v.astype("U")
        if k in _DBL: v = rint_vec(v)                           # column R holds as double
        d[k] = v
    # POSIX newlines are already the default; omitting the renamed keyword also
    # supports pandas 1.3.5 in the existing pinned QC image.
    # gzip.compress gained its mtime argument in Python 3.8. GzipFile supports
    # deterministic headers in Python 3.7, used by the pinned QC container.
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, compresslevel=6, mtime=0) as handle:
        handle.write(pd.DataFrame(d).to_csv(sep="\t", index=False, header=header).encode())
    return buffer.getvalue()

def write_tsv(path, cols, n, dbl=(), step=2_000_000):
    """dbl: whole-number columns that R holds as double (written 1e+05 style when shorter)."""
    global _COLS, _DBL
    _COLS, _DBL = cols, set(dbl)
    log(f"writing {path} ({n} rows)")
    jobs = [(a, min(a + step, n), a == 0) for a in range(0, max(n, 1), step)]
    with open(path, "wb") as f:
        if len(jobs) == 1: f.write(_chunk(jobs[0])); return
        with mp.get_context("fork").Pool(min(NPROC, len(jobs))) as p:
            for blob in p.imap(_chunk, jobs): f.write(blob)


# ---------- annotation: riboWaltz create_annotation() = GenomicFeatures makeTxDbFromGFF + exonsBy/cdsBy/UTRs ----------
def read_gtf(path):
    """exons per transcript (in exon rank order) and l_tr / l_utr5 / l_cds / l_utr3.
    CDS = CDS features plus stop_codon features (makeTxDbFromGRanges .make_splicings merges stop codons into the CDS)."""
    ex, cds, where = {}, {}, {}
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    for line in (gzip.open(path, "rt") if path.endswith(".gz") else open(path)):
        if line[0] == "#": continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("exon", "CDS", "stop_codon"): continue
        m = tid_re.search(f[8])
        if not m: continue
        tx = m.group(1)
        if f[2] == "exon":
            ex.setdefault(tx, []).append((int(f[3]), int(f[4])))
            where[tx] = (f[0], f[6])
        else:
            cds.setdefault(tx, []).append((int(f[3]), int(f[4])))
    anno = {}
    for tx, exons in ex.items():
        chrom, strand = where[tx]
        exons.sort(key=lambda e: -e[0] if strand == "-" else e[0])  # rank by position (.infer_rank_from_position)
        l_tr = sum(e - s + 1 for s, e in exons)
        l5 = lc = l3 = 0
        if tx in cds:
            iv = sorted(cds[tx]); merged = [list(iv[0])]
            for s, e in iv[1:]:
                if s <= merged[-1][1] + 1: merged[-1][1] = max(merged[-1][1], e)
                else: merged.append([s, e])
            lc = sum(e - s + 1 for s, e in merged)
            lo, hi = merged[0][0], merged[-1][1]
            up = sum(max(0, min(e, lo - 1) - s + 1) for s, e in exons)    # exon bases left of the CDS
            down = sum(max(0, e - max(s, hi + 1) + 1) for s, e in exons)  # exon bases right of the CDS
            l5, l3 = (up, down) if strand == "+" else (down, up)
        anno[tx] = (chrom, strand, exons, l_tr, l5, lc, l3)
    return anno


def tx_sequences(fasta, anno, names):
    """psite_info(fasta_genome = TRUE): exons pasted in rank order, reverse complement on the minus strand."""
    comp = bytes.maketrans(b"ACGTMRWSYKVHDBN", b"TGCAKYWSRMBDHVN")  # Biostrings reverseComplement (IUPAC)
    fa = pysam.FastaFile(fasta)
    have = set(fa.references)
    seqs, by_chrom = {}, {}
    for tx in names: by_chrom.setdefault(anno[tx][0], []).append(tx)
    for chrom, txs in by_chrom.items():
        if chrom not in have: continue
        g = fa.fetch(chrom).upper()  # one read per chromosome
        for tx in txs:
            _, strand, exons, *_ = anno[tx]
            if strand == "+":
                seqs[tx] = "".join(g[a - 1:b] for a, b in exons).encode()
            else:  # exons are in rank (5'->3') order: join them in genome order, then reverse complement the whole
                seqs[tx] = "".join(g[a - 1:b] for a, b in reversed(exons)).encode().translate(comp)[::-1]
    return seqs


# ---------- reads: riboWaltz bamtolist() / identify_psites.R read_bam_with_names() ----------
_BAM = None

def _read_part(job):
    """one slice of the BAM: all records of transcripts tids (or the whole file), in file order."""
    path, index, tids = job
    ok, keep_names = _BAM
    T, S, E, N = array("i"), array("i"), array("i"), []
    eligible = 0
    with pysam.AlignmentFile(path, "rb", index_filename=index, check_sq=False, threads=1 if tids else min(NPROC, 4)) as bam:
        its = [bam.fetch(bam.get_reference_name(t)) for t in tids] if tids else [bam.fetch(until_eof=True)]  # not bam.references[t]: rebuilds the whole list each call
        for it in its:
            for r in it:
                if r.flag & 20: continue  # 4 unmapped, 16 minus strand
                t = r.reference_id
                s, e = r.reference_start, r.reference_end
                if abs(r.infer_query_length() - (e - s)) > 5: continue
                eligible += 1
                if not ok[t]: continue
                T.append(t); S.append(s + 1); E.append(e)
                if keep_names:
                    if r.query_name in (None, "", "*"):
                        raise ValueError("Genomic P-site tracks require BAM read names")
                    N.append(r.query_name)
    return (np.frombuffer(T, np.int32).astype(np.int64), np.frombuffer(S, np.int32).astype(np.int64),
            np.frombuffer(E, np.int32).astype(np.int64), np.array(N, dtype="S") if keep_names else None, eligible)


def read_bam(path, ok, keep_names):
    """mapped (readGAlignments), |qwidth - width| <= 5, + strand, transcript in the annotation.
    Returns tid, end5 (1-based), end3, read names (or None), in file order.
    A coordinate-sorted BAM is indexed and read in parallel by groups of transcripts; joining the groups in
    transcript order gives back the file order exactly. Anything else is read in one pass."""
    global _BAM
    _BAM = (ok, keep_names)
    with pysam.AlignmentFile(path, "rb", check_sq=False) as h:
        refs = list(h.references)
        sorted_bam = h.header.to_dict().get("HD", {}).get("SO") == "coordinate"
    if sorted_bam and NPROC > 1:
        index = os.path.basename(path) + ".psite.bai"
        pysam.index("-@", str(NPROC), path, index)
        try:
            with pysam.AlignmentFile(path, "rb", index_filename=index, check_sq=False) as h:
                statistics = h.get_index_statistics()
            per_ref = np.zeros(len(refs), np.int64)
            name_to_tid = {c: i for i, c in enumerate(refs)}
            for st in statistics: per_ref[name_to_tid[st.contig]] = st.mapped
            if per_ref.sum() and not per_ref[np.asarray(ok, dtype=bool)].sum():
                raise ValueError("BAM reference transcript IDs not found in the GTF annotation")
            tids = [t for t in range(len(refs)) if per_ref[t] > 0 and ok[t]]
            target = max(1, per_ref[tids].sum() // (NPROC * 4))
            groups, cur, size = [], [], 0
            for t in tids:
                cur.append(t); size += per_ref[t]
                if size >= target: groups.append(cur); cur, size = [], 0
            if cur: groups.append(cur)
            if groups:
                with mp.get_context("fork").Pool(min(NPROC, len(groups))) as p:
                    parts = p.map(_read_part, [(path, index, g) for g in groups])
            else:
                parts = []
        finally:
            os.remove(index)
    else:
        parts = [_read_part((path, None, None))]
    T = np.concatenate([x[0] for x in parts]) if parts else np.zeros(0, np.int64)
    S = np.concatenate([x[1] for x in parts]) if parts else np.zeros(0, np.int64)
    E = np.concatenate([x[2] for x in parts]) if parts else np.zeros(0, np.int64)
    if not len(T) and sum(x[4] for x in parts):
        raise ValueError("BAM reference transcript IDs not found in the GTF annotation")
    names = None
    if keep_names:
        names = np.concatenate([x[3] for x in parts]) if len(T) else np.array([], dtype="S1")
        if len(names) and (names == b"*").any(): sys.exit("Genomic P-site tracks require BAM read names")
    return refs, T, S, E, names


# ---------- small inputs for plot_psite_qc.R ----------
# Every riboWaltz QC plot needs only a slice of the reads (those near a start or stop codon) or counts (per length,
# per frame, per region, per codon). plot_psite_qc.R turns these back into tables that give riboWaltz's own plot
# functions exactly the counts they would get from the full data, so the BAM is not read a second time.
# Window sizes match the R script's calls: rends_heat / metaprofile_psite(utr5l = 25, cdsl = 40, utr3l = 25).
U5L, CDSL, U3L = 25, 40, 25


def ref_lengths(refs, anno, plot_tx):
    """l_utr5, l_cds, l_utr3 per BAM reference; -1 for transcripts not in the plotting annotation (annotation.dt)."""
    a = np.array([anno[r][4:7] if r in plot_tx else (-1, -1, -1) for r in refs], dtype=np.int64).reshape(-1, 3)
    return a[:, 0], a[:, 1], a[:, 2]


def write_parts(path, parts, names):
    """parts: [(sample, {column: array})]; one table with a sample column first."""
    lookup = np.array([p[0] for p in parts] or [""])
    codes = np.concatenate([np.full(len(c[names[0]]), i) for i, (_, c) in enumerate(parts)] or [np.zeros(0, np.int64)])
    cols = {"sample": (lookup, codes)}
    for k in names:
        cols[k] = np.concatenate([c[k] for _, c in parts] or [np.zeros(0, np.int64)])
    write_tsv(path, cols, len(codes))


def write_qc_reads(d, anno, tx_names, samples, lenpass, kept, settings):
    """Inputs for the read-based plots: rlength_distr, rends_heat, psite(plot = TRUE)."""
    if not d:
        return
    os.makedirs(d, exist_ok=True)
    cols = {"transcript": np.array(tx_names)}
    for key, i in (("l_tr", 3), ("l_utr5", 4), ("l_cds", 5), ("l_utr3", 6)):
        cols[key] = np.array([anno[t][i] for t in tx_names], dtype=np.int64)
    write_tsv(os.path.join(d, "annotation.tsv.gz"), cols, len(tx_names))  # annotation.dt as the R script plots with
    with open(os.path.join(d, "settings.tsv"), "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("key", "value"))
        writer.writerows(settings.items())
    plot_tx = set(tx_names)
    lengths, starts, ends = [], [], []
    for name, s in samples.items():
        T, S, E = s["T"], s["S"], s["E"]
        L = E - S + 1
        top = int(L.max()) + 1 if len(L) else 1
        n_all = np.bincount(L, minlength=top)                           # reads.ls (before the length filters)
        f = lenpass.get(name)                                           # filtered.ls (after both length filters)
        n_f = n_s = np.zeros(top, np.int64)
        if f is not None:
            st = (f["S"] <= f["cs"]) & (f["E"] >= f["cs"])              # reads on the start codon
            n_f, n_s = np.bincount(f["L"], minlength=top), np.bincount(f["L"][st], minlength=top)
            starts.append((name, {"length": f["L"][st], "end5": f["S"][st], "end3": f["E"][st],
                                  "cds_start": f["cs"][st], "cds_stop": f["ce"][st]}))
        ls = np.nonzero(n_all)[0]
        lengths.append((name, {"length": ls, "all": n_all[ls], "filtered": n_f[ls], "start": n_s[ls]}))
        # rends_heat(): reads on transcripts with l_utr5 >= 25, l_cds > 82, l_utr3 >= 25 with an end in a window
        u5, lc, u3 = (x[T] for x in ref_lengths(s["refs"], anno, plot_tx))
        cs, ce = s["cs_t"][T], s["ce_t"][T]
        w = lambda x, lo, hi: (x >= lo) & (x <= hi)
        m = ((u5 >= U5L) & (lc > 2 * (CDSL + 1)) & (u3 >= U3L) &
             (w(S - cs, -U5L, CDSL) | w(S - ce, -CDSL, U3L) | w(E - cs, -U5L, CDSL) | w(E - ce, -CDSL, U3L)))
        ends.append((name, {"length": L[m], "end5": S[m], "end3": E[m], "cds_start": cs[m], "cds_stop": ce[m]}))
    write_parts(os.path.join(d, "lengths.tsv.gz"), lengths, ["length", "all", "filtered", "start"])
    write_parts(os.path.join(d, "start_codon_reads.tsv.gz"), starts, ["length", "end5", "end3", "cds_start", "cds_stop"])
    write_parts(os.path.join(d, "read_end_window_reads.tsv.gz"), ends, ["length", "end5", "end3", "cds_start", "cds_stop"])
    with open(os.path.join(d, "samples.tsv"), "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample", "length_filters", "passed"))
        writer.writerows((name, int(name in lenpass), int(name in kept)) for name in samples)


def qc_psite_parts(s, anno, plot_tx, reg, codon):
    """Inputs for the P-site plots of one sample: region_psite, frame_psite(_length), metaprofile_psite,
    codon_usage_psite. Counts where riboWaltz only counts; P-sites near start / stop for the metaprofile."""
    u5, lc, u3 = (x[s["T"]] for x in ref_lengths(s["refs"], anno, plot_tx))
    L, pfs, pfst = s["L"], s["pfs"], s["pfst"]
    out = {}
    m = (s["cs"] != 0) & (s["ce"] != 0)                                  # frame_psite / frame_psite_length
    u, n = np.unique(L[m] * 12 + reg[m].astype(np.int64) * 3 + pfs[m] % 3, return_counts=True)
    out["frames"] = {"length": u // 12, "region": REGIONS[(u % 12) // 3], "frame": u % 3, "n": n}
    m = (u5 > 0) & (lc > 0) & (lc % 3 == 0) & (u3 > 0)                   # region_psite
    r = np.bincount(reg[m], minlength=4)
    out["regions"] = {"region": REGIONS[:3], "n": r[:3]}
    m = (lc > 0) & (lc % 3 == 0) & (pfs % 3 == 0) & (reg == 1)          # codon_usage_psite (P-site codons in the CDS)
    u, n = np.unique(codon[m], return_counts=True)
    out["codons"] = {"codon": u.astype("U"), "n": n}
    m = ((u5 >= U5L) & (lc >= 2 * (CDSL + 1)) & (lc % 3 == 0) & (u3 >= U3L) &
         (((pfs >= -U5L) & (pfs <= CDSL)) | ((pfst >= -CDSL) & (pfst <= U3L))))   # metaprofile_psite
    out["metaprofile"] = {"length": L[m], "psite_from_start": pfs[m], "psite_from_stop": pfst[m]}
    return out


def link_qc_table(directory, filename):
    if directory:
        target = os.path.join(directory, filename)
        if os.path.lexists(target):
            os.unlink(target)
        os.link(filename, target)


def write_filter_status(samples, lenpass, kept):
    """Record every input sample, including samples with no scientific outputs."""
    with open("psite_filter_status.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample", "status", "reason", "retained_lengths"))
        for name, sample in samples.items():
            lengths = sorted(set(lenpass[name]["L"].tolist())) if name in lenpass else []
            reason = ""
            if name not in kept:
                if not len(sample["T"]):
                    reason = "No reads remained after import and transcript selection."
                elif not lengths:
                    reason = "No read lengths passed the periodicity and length filters."
                else:
                    reason = "No reads overlapping the start codon after filtering."
                print(f"P-site analysis skipped for {name}: {reason}")
            writer.writerow((name, "passed" if name in kept else "skipped", reason,
                             ",".join(map(str, lengths))))


# ---------- riboWaltz psite() ----------
def r_and(a, b):
    if a is False or b is False: return False
    return None if a is None or b is None else True

def r_or(a, b):
    if a is True or b is True: return True
    return None if a is None or b is None else False

def r_cmp(x, y, op):
    if x is None or (isinstance(x, float) and math.isnan(x)): return None
    return bool(op(x, y))

def r_if(x, what):
    if x is None: sys.exit(f"riboWaltz psite() would stop here (NA in {what})")
    return x

def tempoff(v):
    """most frequent distance that is a strict local maximum with both neighbours present, else NA."""
    vals, cnt = np.unique(v, return_counts=True)
    d = dict(zip(vals.tolist(), cnt.tolist()))
    for i in np.argsort(-cnt, kind="stable"):  # sort(table, decreasing = TRUE) is stable
        x, c = int(vals[i]), int(cnt[i])
        if x + 1 in d and x - 1 in d and c > d[x + 1] and c > d[x - 1]: return float(x)
    return math.nan

def adj_off(v, add, best):
    lo, hi = int(v.min()) - 2, int(v.max()) + add
    t = np.bincount(v - lo, minlength=hi - lo + 1).astype(np.int64)
    t[0:2] = t[2] + 1
    locmax = lo + np.where(np.diff(np.sign(np.diff(t))) == -2)[0] + 1
    return float(locmax[np.argmin(np.abs(locmax - best))]) if len(locmax) else best

def best_tab(keys, perc):
    """offset_temp[!is.na(offset_from_5), list(perc = sum(percentage)), by = key][perc == max(perc)] -> (key, perc)."""
    groups = {}
    for k, p in zip(keys, perc):
        groups.setdefault("NA" if math.isnan(k) else k, []).append(p)
    if not groups: sys.exit("riboWaltz psite() would stop here (no offsets)")
    sums = {k: math.fsum(v) for k, v in groups.items()}  # data.table gsum accumulates in long double
    top = [k for k, s in sums.items() if s == max(sums.values())]
    if len(top) > 1: sys.exit(f"riboWaltz psite() would stop here (tied best offsets {top})")
    k = top[0]
    return (math.nan if k == "NA" else k), sums[top[0]]

def r_round3(x):
    return float(f"{round(x, 3):.3f}")  # as.numeric(format(round(x, 3), nsmall = 4))

def psite_offsets(L, e5, e3, cs, extremity, flanking=6):
    lev = np.unique(L)
    d5, d3 = e5 - cs, e3 - cs
    sub = (d5 <= -flanking) & (d3 >= flanking - 1)
    sL, s5, s3 = L[sub], d5[sub], d3[sub]
    if not len(sL): sys.exit("riboWaltz psite() would stop here (no reads around the start codon)")
    minlen = int(sL.min())
    cnt = np.bincount(np.searchsorted(lev, sL), minlength=len(lev))
    perc = cnt / cnt.sum() * 100
    off5 = np.full(len(lev), math.nan); off3 = np.full(len(lev), math.nan)
    for i, l in enumerate(lev):
        m = sL == l
        if m.any(): off5[i], off3[i] = tempoff(s5[m]), tempoff(s3[m])
    has5 = ~np.isnan(off5)
    o5, b5 = best_tab(off5[has5], perc[has5])
    o3, b3 = best_tab(off3[has5], perc[has5])  # riboWaltz filters on offset_from_5 here too
    auto = extremity == "auto"
    c3end = r_or(r_and(auto, r_or(r_and(b3 > b5, r_cmp(o3, minlen - 2, lambda a, b: a <= b)),
                                  r_and(b3 <= b5, r_cmp(o5, minlen - 1, lambda a, b: a > b)))), extremity == "3end")
    if r_if(c3end, "extremity choice"):
        best = o3
        corr3 = np.array([adj_off(s3[sL == l], 0, best) if (sL == l).any() else best for l in lev])
        corr5 = -corr3 + lev - 1
    else:
        c5end = r_or(r_and(auto, r_or(r_and(b3 <= b5, r_cmp(o5, minlen - 1, lambda a, b: a <= b)),
                                      r_and(b3 > b5, r_cmp(o3, minlen - 2, lambda a, b: a > b)))), extremity == "5end")
        if not r_if(c5end, "extremity choice"): sys.exit("riboWaltz psite() would stop here (no extremity)")
        best = o5
        corr5 = np.abs(np.array([adj_off(s5[sL == l], 1, best) if (sL == l).any() else best for l in lev]))
        corr3 = np.abs(corr5 - lev + 1)
    tot = np.bincount(np.searchsorted(lev, L), minlength=len(lev))
    return pd.DataFrame({"length": lev, "total_percentage": [r_round3(x) for x in tot / tot.sum() * 100],
                         "start_percentage": [r_round3(x) for x in perc], "around_start": np.where(perc == 0, "F", "T"),
                         "offset_from_5": np.abs(off5), "offset_from_3": off3,
                         "corrected_offset_from_5": corr5.astype(float), "corrected_offset_from_3": corr3.astype(float)})


def main():
    a = sys.argv[1:]
    if a in (["-h"], ["--help"]):
        print(__doc__)
        return
    if not 11 <= len(a) <= 13:
        sys.exit(__doc__)
    bams, gtf, fasta, length_range = a[0].split(","), a[1], a[2], a[3]
    period, method = int(a[4]), a[5]
    excl_start, excl_stop = float(a[6]), float(a[7])
    tx_info, per_sample = a[8], a[9].upper() == "TRUE"
    keep_names = a[10].upper() == "TRUE"
    scope = a[11] if len(a) >= 12 else "representative"
    if scope not in ("representative", "all_cds"):
        sys.exit("PSITE_TRANSCRIPTS must be representative or all_cds")
    if per_sample and len(bams) != 1:
        sys.exit("per-sample mode takes one BAM")
    if method not in ("ribowaltz", "global_max_5end"):
        sys.exit("Incorrect P-site offset method option. Available options are 'global_max_5end` or 'rbowaltz'")
    os.makedirs("ribowaltz_qc", exist_ok=True)
    lmin, lmax = (int(x) for x in length_range.split(":"))
    if lmin < 1 or lmin > lmax:
        sys.exit("LENGTH_RANGE must be a positive min:max range")
    if not 10 <= period <= 100:
        sys.exit("PERIODICITY must be between 10 and 100")
    versions = {"python": platform.python_version(), "numpy": np.__version__,
                "pandas": pd.__version__, "pysam": pysam.__version__,
                "riboWaltz algorithm (Python port)": "1.2.0"}
    runtime = dict(versions, implementation="python", algorithm="riboWaltz 1.2.0",
                   workers=NPROC, transcript_scope=scope, method=method)
    with open("psite_runtime.txt", "w") as handle:
        json.dump(runtime, handle, indent=2)
        handle.write("\n")
    with open("versions.yml", "w") as handle:
        # JSON is also valid YAML, without requiring an additional dependency.
        json.dump({os.environ.get("PSITE_PROCESS", "IDENTIFY_PSITES"): versions}, handle, indent=2)
        handle.write("\n")
    log("Python riboWaltz calculations; workers=" + str(NPROC))
    qc_dir = os.environ.get("PSITE_QC_DIR")

    anno = read_gtf(gtf)
    log(f"GTF: {len(anno)} transcripts")
    keep_tx = set(pd.read_csv(tx_info, sep="\t", usecols=["transcript_id"], dtype=str)["transcript_id"])

    samples = {}
    for b in bams:
        base = os.path.basename(b)
        name = re.split(".transcriptome.dedup.sorted.bam", base)[0]
        name = re.split(".Aligned.toTranscriptome.sorted.out.bam", name)[0]
        if per_sample and len(a) >= 13:
            if len(bams) != 1: sys.exit("per-sample mode takes one BAM")
            name = a[12]
        if not name or name in (".", "..") or os.path.basename(name) != name or any(c in name for c in "\t\r\n"):
            sys.exit("Sample IDs must be nonempty filenames without path separators or control characters")
        if name in samples:
            sys.exit("Duplicate sample ID: " + name)
        with pysam.AlignmentFile(b, "rb", check_sq=False) as h: refs = list(h.references)
        ok = [r in anno for r in refs]
        refs, T, S, E, N = read_bam(b, ok, keep_names)
        log(f"{name}: {len(T)} alignments after riboWaltz import filters")
        refs = np.array(refs)
        cs = np.array([anno[r][4] + 1 if r in anno else 0 for r in refs], dtype=np.int64)
        ce = np.array([anno[r][4] + anno[r][5] if r in anno else 0 for r in refs], dtype=np.int64)
        cs[(cs == 1) & (ce == 0)] = 0
        intx = np.array([r in keep_tx for r in refs])[T] if len(T) else np.zeros(0, bool)
        samples[name] = dict(bam=base, refs=refs, cs_t=cs, ce_t=ce, T=T[intx], S=S[intx], E=E[intx],
                             N=N[intx] if N is not None else None)

    samples = dict(sorted(samples.items()))  # reads.ls[order(names(reads.ls))]
    tx_names = sorted(anno)  # create_annotation() result is keyed (sorted) by transcript
    if scope == "all_cds":
        observed = set()
        for s in samples.values(): observed |= set(s["refs"][np.unique(s["T"])].tolist())
        tx_names = [t for t in tx_names if t in observed and anno[t][5] > 0]

    # length_filter(periodicity) then length_filter(custom); drop empty samples; drop samples with no start-codon reads
    kept, lenpass = {}, {}
    for name, s in samples.items():
        T, S, E = s["T"], s["S"], s["E"]
        L = E - S + 1; cs, ce = s["cs_t"][T], s["ce_t"][T]
        keep = []
        for end in (S, E):
            m = (cs != 0) & (end - cs >= 0) & (ce - end >= 0)
            lens, frame = L[m], (end[m] - cs[m]) % 3
            ok_len = set()
            if len(lens):
                df = pd.DataFrame({"l": lens, "f": frame}).value_counts().rename("n").reset_index()
                df["p"] = df["n"] / df.groupby("l")["n"].transform("sum") * 100
                ok_len = set(df.loc[df["p"] >= period, "l"].tolist())
            keep.append(ok_len)
        m = np.isin(L, list(keep[0] & keep[1]))
        if not m.any(): continue
        m &= (L >= lmin) & (L <= lmax)
        if not m.any(): continue
        lenpass[name] = dict(S=S[m], E=E[m], L=L[m], cs=cs[m], ce=ce[m])
        if not ((S[m] <= cs[m]) & (E[m] >= cs[m])).any():
            print("No reads overlapping start codon. Removing sample from analysis."); continue
        kept[name] = dict(s, T=T[m], S=S[m], E=E[m], L=L[m], cs=cs[m], ce=ce[m], N=s["N"][m] if s["N"] is not None else None)
    write_filter_status(samples, lenpass, kept)
    write_qc_reads(qc_dir, anno, tx_names, samples, lenpass, kept,
                   {"periodicity": period, "min_length": lmin, "max_length": lmax,
                    "method": method, "transcript_scope": scope, "per_sample": int(per_sample)})
    log("QC read inputs written" if qc_dir else "no PSITE_QC_DIR: QC plot inputs not written")
    if not kept:
        print("P-site analysis skipped: no samples passed the filters.")
        return

    # psite() and psite_info()
    offsets = []
    for name, s in kept.items():
        off = psite_offsets(s["L"], s["S"], s["E"], s["cs"], "auto" if method == "ribowaltz" else "5end")
        if method == "global_max_5end":
            off["corrected_offset_from_5"] = off["offset_from_5"]; off["corrected_offset_from_3"] = off["offset_from_3"]
        off["sample"] = name
        offsets.append(off)
        c3 = off["corrected_offset_from_3"].to_numpy()[np.searchsorted(off["length"].to_numpy(), s["L"])]
        if np.isnan(c3).any(): sys.exit("riboWaltz psite_info() would stop here (NA P-site offset)")
        s["P"] = s["E"] - c3.astype(np.int64)
    off = pd.concat(offsets)
    write_tsv("psite_offset.tsv.gz", {k: (np.array([fnum(x) for x in off[k]]) if off[k].dtype.kind == "f" else off[k].to_numpy())
                                      for k in off.columns}, len(off))
    link_qc_table(qc_dir, "psite_offset.tsv.gz")

    log("offsets done")
    need = sorted({t for s in kept.values() for t in s["refs"][np.unique(s["T"])].tolist()})
    seqs = tx_sequences(fasta, anno, need)
    log(f"{len(seqs)} transcript sequences")
    qc_parts = {}
    for name, s in kept.items():
        o = np.lexsort((s["E"], s["S"], s["T"]))  # setorder(dt, transcript, end5, end3): stable, transcript in BAM order
        for k in ("T", "S", "E", "L", "cs", "ce", "P"): s[k] = s[k][o]
        if s["N"] is not None: s["N"] = s["N"][o]
        T, P, cs, ce = s["T"], s["P"], s["cs"], s["ce"]
        pfs = np.where(ce == 0, 0, P - cs); pfst = np.where(ce == 0, 0, P - ce)
        reg = np.zeros(len(P), np.int8)
        reg[(pfs >= 0) & (pfst <= 0)] = 1; reg[pfst > 0] = 2; reg[ce == 0] = 3
        s["pfs"], s["pfst"] = pfs, pfst
        # p_site_codon: Biostrings::subseq(sequence, psite, psite + 2)
        tids = np.unique(T)
        blob, start, tlen = bytearray(), np.zeros(len(s["refs"]), np.int64), np.full(len(s["refs"]), -1, np.int64)
        for t in tids.tolist():
            sq = seqs.get(str(s["refs"][t]))
            if sq is None: sys.exit(f"no genome sequence for {s['refs'][t]}")
            start[t], tlen[t] = len(blob), len(sq); blob += sq
        if ((P < 1) | (P + 2 > tlen[T])).any(): sys.exit("riboWaltz psite_info() would stop here (codon outside transcript)")
        buf = np.frombuffer(bytes(blob), np.uint8)
        i = start[T] + P - 1
        codon = np.stack([buf[i], buf[i + 1], buf[i + 2]], axis=1).copy().view("S3").ravel()
        cols = {"transcript": (s["refs"], T), "end5": s["S"], "psite": P, "end3": s["E"], "length": s["L"],
                "cds_start": cs, "cds_stop": ce, "psite_from_start": pfs, "psite_from_stop": pfst,
                "psite_region": (REGIONS, reg), "p_site_codon": codon, "sample": name}
        if s["N"] is not None: cols["read_name"] = s["N"]
        write_tsv(f"{name}.psite.tsv.gz", cols, len(P),
                  dbl=("psite", "cds_start", "cds_stop", "psite_from_start", "psite_from_stop"))
        if qc_dir: qc_parts[name] = qc_psite_parts(s, anno, set(tx_names), reg, codon)
    if qc_dir:
        for key, names in (("frames", ["length", "region", "frame", "n"]), ("regions", ["region", "n"]),
                           ("codons", ["codon", "n"]), ("metaprofile", ["length", "psite_from_start", "psite_from_stop"])):
            write_parts(os.path.join(qc_dir, f"psite_{key}.tsv.gz"), [(n, p[key]) for n, p in qc_parts.items()], names)
        log("QC P-site inputs written")

    # codon_coverage(psite = FALSE / TRUE)
    A = pd.DataFrame([(t, *anno[t][4:7]) for t in tx_names], columns=["transcript", "l_utr5", "l_cds", "l_utr3"])
    B = A[(A.l_utr5 > 0) & (A.l_cds > 0) & (A.l_cds % 3 == 0) & (A.l_utr3 > 0)].reset_index(drop=True)
    st0 = (B.l_utr5 % 3).to_numpy(); u5 = (B.l_utr5 - st0).to_numpy(); lc = B.l_cds.to_numpy()
    u3 = (B.l_utr3 - B.l_utr3 % 3).to_numpy(); nb = (u5 + lc + u3) // 3
    base = np.concatenate([[0], np.cumsum(nb)]); n = int(base[-1])
    row = np.repeat(np.arange(len(B)), nb); k = np.arange(n) - base[:-1][row]
    bstart = st0[row] + 3 * k
    fcs = (bstart - (st0[row] + u5[row])) // 3; fcst = (bstart - (st0[row] + u5[row] + lc[row] - 3)) // 3
    breg = np.zeros(n, np.int8); breg[(fcs >= 0) & (fcst <= 0)] = 1; breg[fcst > 0] = 2
    bcols = {"transcript": (B.transcript.to_numpy(), row), "start": bstart, "end": bstart + 3,
             "from_cds_start": fcs, "from_cds_stop": fcst, "region": (REGIONS, breg)}
    brow = {t: i for i, t in enumerate(B.transcript)}
    for psite_mode, fname in ((False, "codon_coverage_rpf.tsv.gz"), (True, "codon_coverage_psite.tsv.gz")):
        cols = dict(bcols)
        for name, s in kept.items():
            r = np.array([brow.get(str(x), -1) for x in s["refs"]])[s["T"]]
            m = r >= 0; r = r[m]; b0 = st0[r]
            if psite_mode:
                kk = (s["P"][m] - b0 - 1) // 3; ok = (kk >= 0) & (kk < nb[r])
                cnt = np.bincount(base[r[ok]] + kk[ok], minlength=n)
            else:
                lo = np.maximum(-((-(s["S"][m] - b0 - 3)) // 3), 0)
                hi = np.minimum((s["E"][m] - b0 - 1) // 3, nb[r] - 1); ok = lo <= hi
                diff = np.bincount(base[r[ok]] + lo[ok], minlength=n + 1) - np.bincount(base[r[ok]] + hi[ok] + 1, minlength=n + 1)
                cnt = np.cumsum(diff)[:n]
            cols[name] = cnt
        write_tsv(fname, cols, n, dbl=("start", "end", "from_cds_start", "from_cds_stop"))

    # cds_coverage(), whole CDS and the start/stop window
    for sn, en, fname in ((0.0, 0.0, "cds_coverage_psite.tsv.gz"),
                          (excl_start, excl_stop, f"cds_plus{fnum(excl_start)}nt_minus{fnum(excl_stop)}nt_coverage_psite.tsv.gz")):
        C = A[A.l_cds > sn + en]
        cols = {"transcript": C.transcript.to_numpy(), "length_cds": C.l_cds.to_numpy()}
        if sn != 0 or en != 0:
            if not (sn.is_integer() and en.is_integer()): sys.exit("exclude_start/exclude_end must be whole numbers")
            cols["length_selection"] = (C.l_cds - int(sn) - int(en)).to_numpy()
        crow = {t: i for i, t in enumerate(C.transcript)}
        for name, s in kept.items():
            m = (s["pfs"] >= sn) & (s["pfst"] <= -en) & (s["pfs"] % 3 == 0)
            r = np.array([crow.get(str(x), -1) for x in s["refs"]])[s["T"][m]]
            cols[name] = np.bincount(r[r >= 0], minlength=len(C))
        write_tsv(fname, cols, len(C), dbl=("length_cds", "length_selection"))


if __name__ == "__main__":
    main()
