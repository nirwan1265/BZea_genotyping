#!/usr/bin/env python
"""bc1_all / 5 merge: one table of placed BC1 k-mers per line and window, with the SNP-site k-mers of the BC1 run.

Output: <ba_dir>/ba_windows.tsv.gz  SAMPLE plant bc1_pool chrom start placed found snp_sites snp_found
        <ba_dir>/ba_summary.tsv     per plant: lines, placed k-mers per window (median), SNP-site k-mers per window (median)
"""
import argparse, glob, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--ba_dir", required=True); ap.add_argument("--snp_dir", required=True)
a = ap.parse_args()
P = pd.read_csv(os.path.join(a.ba_dir, "pools.tsv"), sep="\t", dtype=str)
P = P[P["ROLE"] == "donor"]
rows = []
for r in P.itertuples():
    ft, ff = os.path.join(a.ba_dir, "famtot", f"{r.teosinte_plant}.tsv"), os.path.join(a.ba_dir, "found", f"{r.SAMPLE}.tsv")
    if not (os.path.exists(ft) and os.path.exists(ff)):
        continue
    t = pd.read_csv(ft, sep="\t", header=None, names=["chrom", "start", "placed"])
    f = pd.read_csv(ff, sep="\t", header=None, names=["chrom", "start", "found"])
    d = t.merge(f, on=["chrom", "start"], how="left").fillna({"found": 0})
    d.insert(0, "bc1_pool", r.teosinte_plant); d.insert(0, "plant", r.plant); d.insert(0, "SAMPLE", r.SAMPLE)
    rows.append(d)
W = pd.concat(rows, ignore_index=True)
snp = []
for p in W["plant"].unique():
    f = os.path.join(a.snp_dir, f"{p}.tsv.gz")
    if os.path.exists(f):
        s = pd.read_csv(f, sep="\t", usecols=["SAMPLE", "chrom", "start", "n_sites", "alt_found"])
        snp.append(s[s["SAMPLE"].isin(W["SAMPLE"])])
if snp:
    S = pd.concat(snp).rename(columns={"n_sites": "snp_sites", "alt_found": "snp_found"})
    W = W.merge(S, on=["SAMPLE", "chrom", "start"], how="outer")
    m = P.set_index("SAMPLE")
    W["plant"] = W["SAMPLE"].map(m["plant"]); W["bc1_pool"] = W["SAMPLE"].map(m["teosinte_plant"])
W["found"] = W["found"].fillna(0).astype(int); W["placed"] = W["placed"].fillna(0).astype(int)
W.to_csv(os.path.join(a.ba_dir, "ba_windows.tsv.gz"), sep="\t", index=False, compression="gzip")
g = W.groupby("plant")
Sm = pd.DataFrame({"lines": g["SAMPLE"].nunique(), "windows_with_placed": g.apply(lambda x: (x.placed > 0).mean()),
                   "placed_per_window_median": g.apply(lambda x: x.loc[x.placed > 0, "placed"].median()),
                   "snp_sites_per_window_median": g.apply(lambda x: x.loc[x.get("snp_sites", 0) > 0, "snp_sites"].median()
                                                          if "snp_sites" in x else float("nan"))})
Sm.to_csv(os.path.join(a.ba_dir, "ba_summary.tsv"), sep="\t")
print(Sm.round(2).to_string()); print(f"WROTE {a.ba_dir}/ba_windows.tsv.gz, ba_summary.tsv")
