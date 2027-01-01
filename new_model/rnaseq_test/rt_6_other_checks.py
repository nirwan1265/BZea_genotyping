#!/usr/bin/env python
"""
rnaseq_test / 6 - two smaller checks.

1. Targeted sequencing, where the SNP and k-mer + BC1 calls differ (from checks/targseq_bins.tsv.gz, step 2.14 of the README).
   AA = no teosinte, AB = intermediate, BB = homozygous teosinte. Output: <out>/targeted_snp_vs_kmer.tsv
2. Are the 220 RNA-seq lines typical? Mb per line where the SNP and k-mer + BC1 calls differ, in the lines with and
   without usable RNA-seq. Output: <out>/disagreement_per_line.tsv

  python rt_6_other_checks.py --zeal <zeal_introgression_finder> --work <work>
"""
import numpy as np, pandas as pd
import rt_common as c

a = c.args(__doc__); CS = c.load_calls(a.zeal); ps = c.pool_summary(); noisy = set(ps[ps.FLAG != "ok"].SAMPLE)
T = pd.read_csv(f"{c.REPO}/data/introgression_bc1/checks/targseq_bins.tsv.gz", sep="\t"); nm = {0: "B73", 1: "SEG", 2: "HOM"}
T["SNP_calls"] = T["ZEAL SNP only (strict)"].map(nm); T["kmer_BC1"] = T["k-mer + BC1"].map(nm)
x = pd.crosstab([T.SNP_calls, T.kmer_BC1], T.truth).reset_index(); x["bins"] = x[["AA", "AB", "BB"]].sum(axis=1)
x.to_csv(f"{a.out}/targeted_snp_vs_kmer.tsv", sep="\t", index=False); print(x.to_string())

tested = set(c.used_lines(a.out, noisy).dna_line); W = 50_000
L = sorted(set(CS["snp"].line) & set(CS["bc1"].line)); A, B = c.to_grid(CS["snp"], L, W), c.to_grid(CS["bc1"], L, W); mb = dict.fromkeys(L, 0.)
for k in A:
    if k in B:
        n = min(len(A[k]), len(B[k])); u, v = A[k][:n], B[k][:n]; mb[k[0]] += ((u != v) & (u >= 0) & (v >= 0)).sum() * W / 1e6
D = pd.DataFrame(dict(line=list(mb), Mb=list(mb.values()))); D["group"] = ["RNA-seq test" if l in tested else "noisy pool" if l in noisy else "other clean lines" for l in D.line]
z = D.groupby("group").Mb.describe()[["count", "50%", "mean", "max"]].rename(columns={"count": "lines", "50%": "median_Mb", "mean": "mean_Mb", "max": "max_Mb"}).round(1)
z.to_csv(f"{a.out}/disagreement_per_line.tsv", sep="\t"); print(z)
