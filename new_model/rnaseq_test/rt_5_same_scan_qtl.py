#!/usr/bin/env python
"""
rnaseq_test / 5 - do the QTL depend on the calls? The same scan, lines and phenotypes, only the calls change.

Lines: the 1,017 clean lines that all four sets have. Markers: ZEAL's 10,994. Model per marker: trait = taxon + teosinte
copies (0, 1, 2) + polygenic background (kinship from the other chromosomes) + error; variance ratio by REML per
chromosome. Threshold: 5% of 500 shuffles within taxon, without kinship, per trait and call set. Two peaks on a
chromosome count as two when the LOD drops by 3 between them.
Phenotypes: ZEAL's corrected ones (zeal_pheno_blues.tsv, columns *v2) and our BLUEs (BZea_spats_BLUEs_combined.csv).
"ours, capped": our DTS and DTA with values beyond median +- 3.5 MAD set to that limit, as ZEAL does.

Outputs in <out>: qtl_same_scan.tsv (QTL per trait and call set), qtl_same_scan_peaks.tsv (the peaks),
                  phenotypes_ours_vs_zeal.tsv (correlations). About 4 minutes.

  python rt_5_same_scan_qtl.py --zeal <zeal_introgression_finder> --work <work>
"""
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
import rt_common as c

a = c.args(__doc__); CS = c.load_calls(a.zeal); info = c.line_info(a.zeal); ps = c.pool_summary()
ph = pd.read_csv(f"{a.zeal}/qtl/zeal_pheno_blues.tsv", sep="\t").set_index("id")
our = pd.read_csv(f"{c.REPO}/data/phenotypes/BZea_spats_BLUEs_combined.csv").dropna(subset=["Sequencing_ID"]).drop_duplicates("Sequencing_ID").set_index("Sequencing_ID")
clean = set(ps[(ps.ROLE == "donor") & (ps.FLAG == "ok")].SAMPLE)
L = sorted(set(CS["snp"].line) & clean & set(CS["bc1"].line) & set(ph.index)); print(len(L), "lines")
mk = pd.read_csv(f"{a.zeal}/qtl/zeal_markers.tsv", sep="\t"); mch = np.array(["chr" + str(z).replace("chr", "") for z in mk.chr]); bp = mk.bp.astype(int).values
tax = info.taxon.reindex(L); T = pd.get_dummies(tax).astype(float).values


def dosage(t):
    o = np.full((len(bp), len(L)), np.nan); g = dict(list(t[t.line.isin(L)].groupby(["line", "chrom"])))
    for k in c.CHROMS:
        i = np.flatnonzero(mch == k); p = bp[i]
        for j, l in enumerate(L):
            x = g.get((l, k))
            if x is None:
                continue
            x = x.sort_values("start"); s, e, q = x.start.values, x.end.values, x.state.values
            m = np.searchsorted(s, p - 1, "right") - 1; ok = (m >= 0) & (p <= e[np.maximum(m, 0)]); v = np.full(len(p), np.nan); v[ok] = q[m[ok]]
            f = ~np.isnan(v)
            if f.any() and not f.all():
                v = np.interp(np.arange(len(p)), np.flatnonzero(f), v[f])             # no call: from the flanking markers
            o[i, j] = v
    return np.nan_to_num(o)


NAME = {"snp": "SNP calls", "comb": "combined set", "fix1": "k-mer", "bc1": "k-mer + BC1"}; G = {k: dosage(CS[k]) for k in NAME}; Kin = {}
for k, X in G.items():
    Z = X - X.mean(1, keepdims=True); per = {q: Z[mch == q].T @ Z[mch == q] for q in c.CHROMS}; s = sum(per.values())
    for q in c.CHROMS:
        m = s - per[q]; Kin[k, q] = m / np.mean(np.diag(m))


def scan(X, K, y, W):
    n = len(y); s, U = np.linalg.eigh(K); s = np.maximum(s, 0); yu, Wu = U.T @ y, U.T @ W

    def nll(h):
        v = h * s + 1 - h; w = 1 / v; M = (Wu * w[:, None]).T @ Wu; r = yu - Wu @ np.linalg.solve(M, (Wu * w[:, None]).T @ yu); p = W.shape[1]
        return .5 * ((n - p) * np.log((r * r * w).sum() / (n - p)) + np.log(v).sum() + np.linalg.slogdet(M)[1])
    h = minimize_scalar(nll, bounds=(0, .98), method="bounded").x; w = np.sqrt(1 / (h * s + 1 - h))
    Q, _ = np.linalg.qr(Wu * w[:, None]); yr = yu * w; yr -= Q @ (Q.T @ yr); Xu = (U.T @ X.T) * w[:, None]; Xu -= Q @ (Q.T @ Xu)
    xx, xy = (Xu ** 2).sum(0), Xu.T @ yr; ok = xx > 1e-6
    return -n / 2 * np.log10(1 - np.where(ok, xy ** 2 / np.maximum(xx, 1e-6) / (yr @ yr), 0)), np.where(ok, xy / np.maximum(xx, 1e-6), 0)


def threshold(X, y, t, nperm=500):
    rg = np.random.default_rng(7); grp = [np.flatnonzero(t == q) for q in np.unique(t)]; yc, Xc = y.copy(), X.copy().astype(float)
    for i in grp:
        yc[i] -= yc[i].mean(); Xc[:, i] -= Xc[:, i].mean(1, keepdims=True)
    P = np.zeros((len(y), nperm))
    for b in range(nperm):
        for i in grp:
            P[i, b] = yc[rg.permutation(i)]
    xx = (Xc ** 2).sum(1); ok = xx > 1; r = (Xc[ok] @ P) ** 2 / xx[ok, None] / (P ** 2).sum(0)
    return np.quantile(-len(y) / 2 * np.log10(1 - r.max(0)), .95)


def peaks(lod, eff, th, drop=3):
    out = []
    for k in c.CHROMS:
        i = np.flatnonzero(mch == k); v = lod[i]; got = []
        for j in np.argsort(-v):
            if v[j] < th:
                break
            if all(min(v[j], v[q]) - v[min(j, q):max(j, q) + 1].min() >= drop for q in got):
                got.append(j); out.append((k, bp[i[j]] / 1e6, v[j], eff[i[j]]))
    return out


ZT = dict(DTS="DTS_CLYv2_cap", DTA="DTA_CLYv2_cap", PH="PH_CLYv2", EH="EH_CLYv2", NBR="NBR_CLYv2", StPi="StPi_CLYv2", LAE="LAE_cly25v2",
          SL="SL_cly23v2", BL="BL_cly23v2", BW="BW_cly23v2", Kinki="Kinki_cly23v2", SPAD="SPAD_CLYv2")
Y = {("ZEAL", t): ph[q].reindex(L).astype(float).values for t, q in ZT.items()}
for t in ("DTS", "DTA", "NBR", "SPAD", "EN", "Prolif", "ASI"):
    Y["ours", t] = our[t].reindex(L).astype(float).values
for t in ("DTS", "DTA"):
    y = Y["ours", t]; m = np.nanmedian(y); q = 3.5 * 1.4826 * np.nanmedian(np.abs(y - m)); Y["ours, capped", t] = np.clip(y, m - q, m + q)
rows, pk = [], []
for (src, t), y0 in Y.items():
    m = np.isfinite(y0); W = T[m]; W = W[:, W.sum(0) > 0]
    for k, X in G.items():
        lod = np.zeros(len(bp)); eff = lod.copy()
        for q in c.CHROMS:
            i = mch == q; lod[i], eff[i] = scan(X[np.ix_(i, m)], Kin[k, q][np.ix_(m, m)], y0[m], W)
        th = threshold(X[:, m], y0[m], tax.values[m]); z = peaks(lod, eff, th)
        rows.append((src, t, NAME[k], int(m.sum()), th, len(z), sum(p[2] >= 6 for p in z), lod.max())); pk += [(src, t, NAME[k], *p) for p in z]
R = pd.DataFrame(rows, columns=["phenotype", "trait", "calls", "lines", "threshold_LOD", "QTL", "QTL_LOD6", "highest_LOD"]).round(2)
R.to_csv(f"{a.out}/qtl_same_scan.tsv", sep="\t", index=False)
pd.DataFrame(pk, columns=["phenotype", "trait", "calls", "chrom", "peak_Mb", "LOD", "effect_per_teosinte_copy"]).round(3).to_csv(f"{a.out}/qtl_same_scan_peaks.tsv", sep="\t", index=False)
print(R[R.phenotype != "ours, capped"].groupby("calls")[["QTL", "QTL_LOD6"]].sum()); print(R[R.trait.isin(["DTS", "DTA"])].pivot_table(index=["phenotype", "trait"], columns="calls", values="QTL"))
ZT.update(EN="EN_cly25v2", Prolif="Prolif_cly25v2"); rows = []
for t, q in ZT.items():
    x, y = our[t].reindex(L).astype(float), ph[q].reindex(L).astype(float); m = x.notna() & y.notna()
    rows.append((t, q, int(m.sum()), np.corrcoef(x[m], y[m])[0, 1], x[m].corr(y[m], method="spearman")))
pd.DataFrame(rows, columns=["trait", "zeal_column", "lines", "pearson", "spearman"]).round(3).to_csv(f"{a.out}/phenotypes_ours_vs_zeal.tsv", sep="\t", index=False)
