#!/usr/bin/env python
"""
rnaseq_test / 3 - where the call sets differ, which one does the RNA-seq support?

1. Each line's chromosomes are cut into stretches with one combination of SNP / fix1 / BC1 calls (50-kb grid). Stretches
   under 0.5 Mb are left out. Agreed stretches are cut to the same lengths as the disputed ones, as a baseline. The cuts
   are random, so they are made 20 times and pooled (one cut alone moved the shares by up to 0.06).
2. In each stretch the RNA reads are asked one question: does the plant carry teosinte there? Each SNP adds the log of
   how well "teosinte" explains its reads against "B73" (at most +4, at least -3, so one SNP cannot decide). A stretch is
   tested if at least 1.5 SNPs are expected to show the teosinte base in a plant that has teosinte there.
3. The RNA is from ONE plant per line, so a truly segregating stretch shows teosinte in only part of the lines. The
   agreed stretches give that rate (B73, segregating, homozygous), within four classes of information. The share of a
   disputed class that is really teosinte (or really segregating) is where its rate falls between the two agreed rates.
4. Wrong Mb of a call set = the Mb of each disputed class x the share in which that set is wrong. Places where all sets
   agree count as right, so the error rates are lower bounds. 95% intervals resample F1 families (2,000 times).
   "comb" is the combining rule applied to the disputed classes (teosinte where either says so, dose from the k-mers).

Outputs in <out>:
  regions_disagree.tsv   every disputed stretch >= 0.5 Mb: line, RNA sample, calls of all sets, evidence, RNA verdict
  baseline_rates.tsv     how often the RNA shows teosinte per class and information class, agreed classes included
  shares.tsv             per disputed class: share that is truly the state named, by region and weighted by Mb
  error_rates.tsv        % of the genome wrong per call set, and differences between sets

  python rt_3_region_test.py --zeal <zeal_introgression_finder> --work <work>
"""
import numpy as np, pandas as pd
import rt_common as c

a = c.args(__doc__); CS = c.load_calls(a.zeal); info = c.line_info(a.zeal); ps = c.pool_summary()
K = c.used_lines(a.out, set(ps[ps.FLAG != "ok"].SAMPLE)); L = K.dna_line.tolist()
ch, po, R, A, S = c.load_rna(a.work); allaf = (A > 0).sum(1) / np.maximum((R + A > 0).sum(1), 1)
si = [S.index(r) for r in K.rna_sample]; r, x = R[:, si], A[:, si]; d = r + x
cx = {k: np.flatnonzero(ch == k) for k in c.CHROMS}
print(len(L), "lines")


def at_sites(t):
    o = np.full((len(po), len(L)), -1, np.int8); g = dict(list(t[t.line.isin(L)].groupby(["line", "chrom"])))
    for j, l in enumerate(L):
        for k, i in cx.items():
            z = g.get((l, k))
            if z is None:
                continue
            z = z.sort_values("start"); s, e, q = z.start.values, z.end.values, z.state.values
            m = np.searchsorted(s, po[i] - 1, "right") - 1; ok = (m >= 0) & (po[i] <= e[np.maximum(m, 0)])
            o[i[ok], j] = q[m[ok]]
    return o


ST = {k: at_sites(CS[k]) for k in ("snp", "fix1", "bc1")}
agreed = np.where((ST["snp"] == ST["fix1"]) & (ST["snp"] == ST["bc1"]), ST["snp"], -1)
P = c.teosinte_site_prob(r, x, agreed, allaf, np.array([str(info.donor[l]) for l in L]))
e = .004                                                                        # other base in a B73 plant (error)
lB = x * np.log(e) + r * np.log(1 - e); lHet = d * np.log(.5); lHom = x * np.log(.98) + r * np.log(.02)
llr = lambda t: np.where(P > 0, np.logaddexp(np.log(np.maximum(P, 1e-9)) + t - lB, np.log(1 - P)), 0.) * (d > 0)
Lhet, Lhom = np.clip(llr(lHet), -3, 4), np.clip(llr(lHom), -3, 4); E = P * (1 - .5 ** d) * (d > 0)

W = 50_000; G = {k: c.to_grid(CS[k], L, W) for k in ("snp", "fix1", "bc1", "comb")}; rows = []


def add(j, k, s, t, code):
    i = cx[k]; u, v = np.searchsorted(po[i], [s * W, t * W]); q = i[u:v]; cb = G["comb"][L[j], k][s:t]; cb = cb[cb >= 0]
    rows.append((j, k, s * W / 1e6, t * W / 1e6, *code, int(np.bincount(cb).argmax()) if len(cb) else -1, E[q, j].sum(),
                 int(((x[q, j] > 0) & (P[q, j] > 0)).sum()), Lhet[q, j].sum(), Lhom[q, j].sum()))


NCUT = 20; rng = np.random.default_rng(3); same, dis = [], []
for j, l in enumerate(L):
    for k in c.CHROMS:
        g = [G[m].get((l, k)) for m in ("snp", "fix1", "bc1")]
        if any(z is None for z in g):
            continue
        n = min(map(len, g)); X = np.stack([z[:n] for z in g])
        code = X[0].astype(int) * 100 + X[1] * 10 + X[2]; code[(X < 0).any(0)] = -1
        br = np.flatnonzero(np.diff(code)) + 1
        for s, t in zip(np.r_[0, br], np.r_[br, n]):
            if code[s] >= 0 and t - s >= 10:
                z = tuple(int(q) for q in X[:, s]); (same if len(set(z)) == 1 else dis).append((j, k, s, t, z))
ln = np.array([t - s for _, _, s, t, _ in dis])
for z in dis:
    add(*z)
for _ in range(NCUT):
    for j, k, s, t, z in same:
        p = s
        while p < t:
            q = min(t, p + int(ln[rng.integers(len(ln))]))
            if q - p >= 10:
                add(j, k, p, q, z)
            p = q
T = pd.DataFrame(rows, columns=["j", "chrom", "start_Mb", "end_Mb", "snp", "fix1", "bc1", "combined", "expected_sites",
                                "teosinte_sites_seen", "logLR_het", "logLR_hom"])
T["Mb"] = T.end_Mb - T.start_Mb; T["cat"] = T.snp.astype(str) + T.fix1.astype(str) + T.bc1.astype(str)
T["teo"] = np.maximum(T.logLR_het, T.logLR_hom) > 0; T["tested"] = T.expected_sites >= 1.5
T["fam"] = [str(info.f1[L[j]]) for j in T.j]

name = {0: "B73", 1: "SEG", 2: "HOM", -1: "no call"}
O = T[T.snp.ne(T.fix1) | T.snp.ne(T.bc1)].copy()
O.insert(0, "line", [L[j] for j in O.j]); O.insert(1, "rna_sample", [K.rna_sample[j] for j in O.j]); O.insert(2, "pedigree", [info.pedigree[l] for l in O.line])
for k in ("snp", "fix1", "bc1", "combined"):
    O[k] = O[k].map(name)
O["rna_says"] = np.where(~O.tested, "too few SNPs", np.where(O.teo, "teosinte", "B73"))
O = O.drop(columns=["j", "cat", "teo", "tested", "fam"]).sort_values(["line", "chrom", "start_Mb"])
O.round(3).to_csv(f"{a.out}/regions_disagree.tsv", sep="\t", index=False)

Q = T[T.tested].copy(); Q["eb"] = pd.cut(Q.expected_sites, [1.5, 3, 6, 12, 1e9], labels=False, include_lowest=True)
fams = np.unique(Q.fam); Q["fk"] = Q.fam.map({f: i for i, f in enumerate(fams)}); one = np.ones(len(fams))
B = Q.groupby(["cat", "eb"]).agg(regions=("teo", "size"), lines=("j", "nunique"), rna_shows_teosinte=("teo", "mean"), Mb=("Mb", "sum")).reset_index()
ag = B.cat.isin(["000", "111", "222"]); B.loc[ag, "regions"] = (B.regions[ag] / NCUT).round().astype(int); B.loc[ag, "Mb"] /= NCUT      # per cut
B.insert(0, "SNP_fix1_BC1", [" / ".join(name[int(q)] for q in z) for z in B.cat]); B["eb"] = B.eb.map({0: "1.5-3", 1: "3-6", 2: "6-12", 3: ">12"})
B.drop(columns="cat").rename(columns={"eb": "expected_sites"}).round(3).to_csv(f"{a.out}/baseline_rates.tsv", sep="\t", index=False)

cats = ["100", "101", "011", "211", "122", "001", "200", "022"]; REF = {"b": "000", "s": "111", "h": "222"}


def tab(by_mb):
    o = {}
    for k in cats + list(REF.values()):
        t = Q[Q.cat == k]; w = t.Mb if by_mb else np.ones(len(t)); n = np.zeros((len(fams), 4)); m = n.copy()
        np.add.at(n, (t.fk, t.eb.astype(int)), w); np.add.at(m, (t.fk, t.eb.astype(int)), w * t.teo); o[k] = (n, m)
    return o


def shares(o, wt):
    ref = {k: (wt @ o[z][1]) / np.maximum(wt @ o[z][0], 1e-9) for k, z in REF.items()}; out = {}
    for k in cats:
        n, N = wt @ o[k][0], (wt @ o[k][0]).sum()
        if N == 0:
            out[k] = (np.nan, np.nan); continue
        v = (wt @ o[k][1]).sum() / N; b, s, h = [(n * ref[z]).sum() / N for z in "bsh"]
        out[k] = (v, (v - b) / (s - b) if k in ("100", "101", "011", "001") else (v - b) / (h - b) if k in ("200", "022")
                  else 1 - (v - s) / (h - s) if k == "211" else (v - s) / (h - s))
    return out


MEAN = {"100": "teosinte", "101": "teosinte", "011": "teosinte", "001": "teosinte", "200": "teosinte", "022": "teosinte",
        "211": "segregating", "122": "homozygous"}
g = np.random.default_rng(5); res = {}; rows = []
for by_mb in (False, True):
    o = tab(by_mb); e0 = shares(o, one); bs = [shares(o, g.multinomial(len(fams), one / len(fams)).astype(float)) for _ in range(2000)]; res[by_mb] = (e0, bs)
    for k in cats:
        v = np.array([z[k][1] for z in bs]); t = Q[Q.cat == k]; lo, hi = np.nanpercentile(v, [2.5, 97.5])
        rows.append((" / ".join(name[int(q)] for q in k), "Mb" if by_mb else "region", len(t), t.j.nunique(), e0[k][0], MEAN[k], e0[k][1], lo, hi))
    if not by_mb:                                                               # keeps the random draws of the first analysis
        for _ in range(1000):
            g.multinomial(len(fams), one / len(fams))
pd.DataFrame(rows, columns=["SNP_fix1_BC1", "weighted_by", "regions", "lines", "rna_shows_teosinte", "share_of", "share", "low95", "high95"]).round(3).to_csv(f"{a.out}/shares.tsv", sep="\t", index=False)

mb = T.groupby("cat").Mb.sum(); tot = mb[cats].sum() + sum(t - s for _, _, s, t, _ in same) * W / 1e6


def wrong(pi):
    q = {k: np.clip(pi[k][1], 0, 1) for k in cats}; m = lambda k: mb.get(k, 0.)
    seg = {k: m(k) * (1 - q[k]) for k in cats}; oth = {k: m(k) * q[k] for k in cats}   # wrong if the set says the state named / the other state
    kmer = seg["011"] + seg["211"] + seg["122"] + seg["022"]
    return {"snp": seg["100"] + seg["101"] + oth["011"] + oth["211"] + oth["122"] + oth["001"] + m("200") + oth["022"],
            "fix1": oth["100"] + oth["101"] + kmer + oth["001"] + oth["200"],
            "bc1": oth["100"] + seg["101"] + kmer + seg["001"] + oth["200"],
            "comb": seg["100"] + seg["101"] + kmer + oth["001"] + seg["200"]}


e0, bs = res[True]; w0 = wrong(e0); wb = pd.DataFrame([wrong(z) for z in bs if all(np.isfinite(z[k][1]) for k in cats)])
rows = [(k, 100 * w0[k] / tot, *np.percentile(100 * wb[k] / tot, [2.5, 97.5]), w0[k] / len(L)) for k in w0]
for u, v in (("snp", "bc1"), ("snp", "fix1"), ("fix1", "bc1"), ("comb", "bc1"), ("snp", "comb")):
    rows.append((f"{u} minus {v}", 100 * (w0[u] - w0[v]) / tot, *np.percentile(100 * (wb[u] - wb[v]) / tot, [2.5, 97.5]), (w0[u] - w0[v]) / len(L)))
Z = pd.DataFrame(rows, columns=["calls", "pct_genome_wrong", "low95", "high95", "wrong_Mb_per_line"]).round(3)
Z.to_csv(f"{a.out}/error_rates.tsv", sep="\t", index=False); print(Z.to_string())
print(pd.read_csv(f"{a.out}/shares.tsv", sep="\t").to_string())
