#!/usr/bin/env python
"""
rnaseq_test / 2 - which DNA line is each RNA sample?

The RNA names look like our pool names (PN1_SID3) but are not the same samples. The RNA plates follow the 2023 field
(CLY23_D4, rep 3) in plot order: plot = 6038 + the SID number. Each sample is then checked with its genotype against
every line, using only the 1-Mb bins where the SNP, fix1 and BC1 calls agree, so that no call set gains from the matching.

Output: <out>/rna_sample_key.tsv
  rna_sample, plot_CLY23_D4, genotype_in_plot, dna_line, genotype_match_rank (1 = the plot's line fits best of all lines),
  best_matching_line, check (confirmed = rank 5 or better, does not match, not testable)

  python rt_2_match_samples.py --zeal <zeal_introgression_finder> --work <work>
"""
import numpy as np, pandas as pd
import rt_common as c

a = c.args(__doc__); CS = c.load_calls(a.zeal); info = c.line_info(a.zeal)
ch, po, R, A, S = c.load_rna(a.work); D = R + A; W = 1_000_000
has, alt = D > 0, A > 0
# sites that carry the other base in few samples (so B73 is the common state)
sel = (has.sum(1) >= 60) & (alt.sum(1) / np.maximum(has.sum(1), 1) <= .10) & (alt.sum(1) >= 2)
off, n = {}, 0
for k in c.CHROMS:
    off[k] = n; n += int(CS["snp"][CS["snp"].chrom == k].end.max() // W) + 2
b = np.array([off[k] + p // W for k, p in zip(ch, po)])
Ab = np.zeros((n, len(S))); Db = Ab.copy(); np.add.at(Ab, b[sel], alt[sel]); np.add.at(Db, b[sel], has[sel])
ALL = sorted(set(CS["snp"].line) | set(CS["bc1"].line)); ix = {l: j for j, l in enumerate(ALL)}


def bins(t):
    o = np.full((n, len(ALL)), np.nan)
    for k, s, e, l, q in zip(t.chrom, t.start, t.end, t.line, t.state):
        if k in off and l in ix:
            o[off[k] + (int(np.ceil((s - W / 2) / W)) if s > W / 2 else 0):off[k] + int((e - W / 2) // W) + 1, ix[l]] = q
    return o


X = {k: bins(CS[k]) for k in ("snp", "fix1", "bc1")}
agreed = np.where((X["snp"] == X["fix1"]) & (X["snp"] == X["bc1"]), X["snp"], np.nan)
have = (np.isfinite(X["snp"]).sum(0) > 1000) & (np.isfinite(X["bc1"]).sum(0) > 1000)
ev = np.clip(Ab * np.log(.05 / .004) + (Db - Ab) * np.log(.95 / .996), -3, 6)       # evidence for teosinte per bin
M = ev.T @ np.nan_to_num((agreed > 0).astype(float)) - ev.T @ np.nan_to_num((agreed == 0).astype(float))
M[:, ~have] = -1e9

fb = pd.read_csv(f"{c.REPO}/data/phenotypes/raw/CLY23_D4_fieldbook.csv", low_memory=False, encoding="utf-8-sig")
plot2geno = fb.drop_duplicates("CLY23_D4").set_index("CLY23_D4").genotype_id.astype(str).str.strip()
nc = pd.read_csv(f"{c.REPO}/data/name_change/name_change_final.csv")
geno2line = dict(zip(nc.new_genotype.astype(str).str.strip(), nc.Sequencing_ID))
geno2line.update(dict(zip(info.pedigree.astype(str).str.strip(), info.index)))
rows = []
for i, s in enumerate(S):
    plot = 6038 + int(s.split("SID")[1]); g = plot2geno.get(plot); l = geno2line.get(g); j = ix.get(l, -1)
    ok = j >= 0 and have[j]; rank = int((M[i] > M[i, j]).sum() + 1) if ok else None
    rows.append((s, plot, g, l, rank, ALL[M[i].argmax()] if ok else "",
                 "not testable" if not ok else "confirmed" if rank <= 5 else "does not match"))
K = pd.DataFrame(rows, columns=["rna_sample", "plot_CLY23_D4", "genotype_in_plot", "dna_line", "genotype_match_rank",
                                "best_matching_line", "check"]).sort_values("plot_CLY23_D4")
K["genotype_match_rank"] = K.genotype_match_rank.astype("Int64")
K.to_csv(f"{a.out}/rna_sample_key.tsv", sep="\t", index=False)
print(K.check.value_counts().to_string()); print("best of all lines:", int((K.genotype_match_rank == 1).sum()))
