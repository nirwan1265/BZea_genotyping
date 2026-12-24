#!/usr/bin/env python
"""fix1 / 9 - export the per-window k-mer scores (r) of every pool as one table, for sharing.

r = B73 single-copy k-mers found in the pool's reads / what our B73 controls find in that window at the pool's
depth (~1 for B73, ~d for DONOR, in between for SEG). The HMM calls B73 / SEG / DONOR from it.

Usage:
  python fx1_9_export_scores.py --hmm_dir /share/maize/ntanduk/kmer/new_model/fix1/with_levels/hmm \
      --b73 /share/maize/ntanduk/kmer/donor_ref/B73.tsv.gz \
      --choice_dir /share/maize/ntanduk/kmer/new_model/fix1/choice \
      --pool_summary /share/maize/ntanduk/kmer/new_model/fix1/with_levels/introgression/pool_summary.tsv \
      --out kmer_window_scores.tsv.gz --rho 1.5

Output columns (one row per pool and window):
  SAMPLE TAXON CHROM START END B73_KMERS INFORMATIVE R OK STATE
  START/END   window in B73 v5 coordinates (0-based start, 100 kb)
  B73_KMERS   single-copy B73 k-mers in the window (the reference count)
  INFORMATIVE 1 if the window was scored with the taxon's informative k-mers (fix 1), else 0
  R           the score (NA where not computed)
  OK          1 if the window was used by the HMM (enough B73 k-mers, not an outlier window), else 0
  STATE       HMM call at the chosen rho (B73 / SEG / DONOR; NA where not called)
A second file <out>.pools.tsv gives per pool: TAXON, ROLE, SIGMA (noise of r), FLAG (ok / NOISY).
"""
import argparse, glob, gzip, os
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--hmm_dir", required=True)
ap.add_argument("--b73", required=True, help="step 19 B73.tsv.gz: the window list the HMM used")
ap.add_argument("--choice_dir", default="", help="fix1 choices <TAXON>.npz (marks informative windows)")
ap.add_argument("--pool_summary", default="", help="pool_summary.tsv of the same run (adds FLAG)")
ap.add_argument("--out", required=True)
ap.add_argument("--rho", type=float, default=1.5, help="switch rate whose calls go in STATE (the run's chosen value)")
ap.add_argument("--window", type=int, default=100000)
a = ap.parse_args()

chrom, start, nb = [], [], []
with gzip.open(a.b73, "rt") as f:
    head = f.readline().rstrip("\n").split("\t")
    ic, ist, iob = head.index("seqname"), head.index("start"), head.index("observed_kmers")
    for line in f:
        p = line.rstrip("\n").split("\t")
        chrom.append(p[ic]); start.append(int(p[ist])); nb.append(p[iob])
chrom = np.array(chrom); start = np.array(start)
end = start.copy()
for c in np.unique(chrom):                       # END = next window's start; last window: start + window
    i = np.where(chrom == c)[0]
    end[i[:-1]] = start[i[1:]]; end[i[-1]] = start[i[-1]] + a.window
n = len(start)

use = {}
if a.choice_dir:
    for f in glob.glob(f"{a.choice_dir}/*.npz"):
        with np.load(f, allow_pickle=True) as z:
            u = z["use_new"].astype(bool)
        if len(u) == n: use[os.path.basename(f)[:-4]] = u

flag = {}
if a.pool_summary and os.path.exists(a.pool_summary):
    with open(a.pool_summary) as f:
        h = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = dict(zip(h, line.rstrip("\n").split("\t"))); flag[p["SAMPLE"]] = p.get("FLAG", "NA")

files = sorted(glob.glob(f"{a.hmm_dir}/*.npz"))
if not files: raise SystemExit(f"no .npz files in {a.hmm_dir}")
names = np.array(["B73", "SEG", "DONOR"])
pools = []
with gzip.open(a.out, "wt") as out:
    out.write("SAMPLE\tTAXON\tCHROM\tSTART\tEND\tB73_KMERS\tINFORMATIVE\tR\tOK\tSTATE\n")
    for fpath in files:
        S = os.path.basename(fpath)[:-4]
        with np.load(fpath, allow_pickle=True) as z:
            r = z["r"].astype(float); ok = z["ok"].astype(bool); tax = str(z["taxon"]); role = str(z["role"])
            sig = float(z["sigma"]); rg = np.array(z["rho_grid"], dtype=float); st = z["states_R"]
        if len(r) != n: raise SystemExit(f"{S}: {len(r)} windows, B73.tsv.gz has {n}")
        j = int(np.argmin(np.abs(rg - a.rho)))
        s = st[j]
        inf = use.get(tax, np.zeros(n, bool))
        for i in range(n):
            out.write(f"{S}\t{tax}\t{chrom[i]}\t{start[i]}\t{end[i]}\t{nb[i]}\t{int(inf[i])}\t"
                      f"{'NA' if not np.isfinite(r[i]) else f'{r[i]:.4f}'}\t{int(ok[i])}\t{names[s[i]] if s[i] >= 0 else 'NA'}\n")
        pools.append((S, tax, role, sig, flag.get(S, "NA")))
with open(a.out.replace(".tsv.gz", "") + ".pools.tsv", "w") as f:
    f.write("SAMPLE\tTAXON\tROLE\tSIGMA\tFLAG\n")
    for p in pools: f.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]:.4f}\t{p[4]}\n")
print(f"{len(pools)} pools x {n} windows -> {a.out}")
