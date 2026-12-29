#!/usr/bin/env python
"""bc1_all / lift: put each BA_BIN bin of a teosinte assembly on B73 v5 and on the HMM's 100-kb windows.

From a minimap2 PAF (assembly = query, B73 v5 = target), primary alignments with MAPQ >= --mapq. For the middle of
each bin of each assembly contig, the longest alignment that covers it gives the B73 position by linear
interpolation along the alignment (exact enough at 100-kb window resolution); the HMM window is the last window
start <= that position on that chromosome (the HMM windows are not on a 100-kb grid).

Output (tsv.gz): contig bin b73_chrom b73_pos window_start   (bin = position // --bin; unplaced bins left out)
"""
import argparse, bisect, gzip, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--paf", required=True)
ap.add_argument("--windows", required=True, help="step 19 B73.tsv.gz (seqname, start): the HMM windows")
ap.add_argument("--mapq", type=int, default=30); ap.add_argument("--bin", type=int, default=10000)
ap.add_argument("--out", required=True)
a = ap.parse_args()

W = pd.read_csv(a.windows, sep="\t", usecols=["seqname", "start"])
wstarts = {c: np.sort(g["start"].values) for c, g in W.groupby("seqname")}

cols = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nmatch", "alen", "mapq"]
rows = []
with gzip.open(a.paf, "rt") as f:
    for line in f:
        x = line.rstrip("\n").split("\t")
        if int(x[11]) < a.mapq or "tp:A:P" not in x[12:]:
            continue
        if x[5] not in wstarts:
            continue
        rows.append([x[0], int(x[1]), int(x[2]), int(x[3]), x[4], x[5], int(x[6]), int(x[7]), int(x[8]),
                     int(x[9]), int(x[10]), int(x[11])])
P = pd.DataFrame(rows, columns=cols)
# pieces from ba_1 are named <contig>__<offset>: back to contig coordinates
if P["q"].str.contains("__").any():
    sp = P["q"].str.rsplit("__", n=1, expand=True)
    off = sp[1].astype(int)
    P["q"] = sp[0]; P["qs"] += off; P["qe"] += off
P["qlen"] = P.groupby("q")["qe"].transform("max")
if P.empty:
    sys.exit(f"ERROR: no alignments with MAPQ >= {a.mapq} in {a.paf}")
print(f"alignments kept: {len(P)}; assembly bases aligned: {(P.qe - P.qs).sum() / 1e9:.2f} Gb")

out = []
for q, g in P.groupby("q"):
    g = g.sort_values("qe" , ascending=False)
    qlen = int(g.qlen.iloc[0]); nb = qlen // a.bin + 1
    mids = np.arange(nb) * a.bin + a.bin // 2
    best = np.full(nb, -1); blen = np.zeros(nb)
    for i, r in enumerate(g.itertuples()):
        lo, hi = r.qs // a.bin, min((r.qe - 1) // a.bin, nb - 1)
        if hi < lo:
            continue
        idx = np.arange(lo, hi + 1)
        idx = idx[(mids[idx] >= r.qs) & (mids[idx] < r.qe)]
        L = r.qe - r.qs
        take = idx[L > blen[idx]]
        best[take] = i; blen[take] = L
    gi = g.reset_index(drop=True)
    for b in np.where(best >= 0)[0]:
        r = gi.iloc[best[b]]
        frac = (mids[b] - r.qs) / max(r.qe - r.qs, 1)
        pos = int(r.ts + frac * (r.te - r.ts)) if r.strand == "+" else int(r.te - frac * (r.te - r.ts))
        ws = wstarts[r.t]; k = bisect.bisect_right(ws, pos) - 1
        if k < 0:
            continue
        out.append((q, int(b), r.t, pos, int(ws[k])))
O = pd.DataFrame(out, columns=["contig", "bin", "b73_chrom", "b73_pos", "window_start"])
O.to_csv(a.out, sep="\t", index=False, compression="gzip")
print(f"bins placed: {len(O)} ({len(O) * a.bin / 1e9:.2f} Gb of assembly) -> {a.out}")
