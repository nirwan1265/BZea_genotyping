#!/usr/bin/env python
"""
rnaseq_test / 4 - the same question in a second way, with the stretches under 0.5 Mb included.

Step 3 gives each stretch a yes or no, so it needs enough SNPs per stretch. Here the SNPs of all stretches of a class are
added up instead: SNPs that show the teosinte base / SNPs expected to show it. Agreed B73, segregating and homozygous
regions give the three reference ratios, and a disputed class falls between two of them. Calls are compared on a 10-kb
grid, with ZEAL's combined set as it is in its file (step 3 applies its rule). 1,000 resamples of F1 families.

Output: <out>/error_rates_all_lengths.tsv

  python rt_4_whole_genome.py --zeal <zeal_introgression_finder> --work <work>
"""
import numpy as np, pandas as pd
import rt_common as c

a = c.args(__doc__); CS = c.load_calls(a.zeal); info = c.line_info(a.zeal); ps = c.pool_summary()
K = c.used_lines(a.out, set(ps[ps.FLAG != "ok"].SAMPLE)); L = K.dna_line.tolist(); KS = ["snp", "fix1", "bc1", "comb"]
ch, po, R, A, S = c.load_rna(a.work); allaf = (A > 0).sum(1) / np.maximum((R + A > 0).sum(1), 1)
si = [S.index(r) for r in K.rna_sample]; r, x = R[:, si], A[:, si]; d = r + x
W = 10_000; G = {k: c.to_grid(CS[k], L, W) for k in KS}
code = np.full(d.shape, -1, np.int32); short = np.zeros(d.shape, bool); mb = {}
for j, l in enumerate(L):
    for k in c.CHROMS:
        g = [G[m][l, k] for m in KS]; n = min(map(len, g)); X = np.stack([z[:n] for z in g]).astype(int); ok = (X >= 0).all(0)
        cd = np.where(ok, X[0] * 1000 + X[1] * 100 + X[2] * 10 + X[3], -1); dis = ok & ~(X == X[0]).all(0)
        br = np.flatnonzero(np.diff(cd)) + 1; sh = np.zeros(n, bool)
        for s, t in zip(np.r_[0, br], np.r_[br, n]):
            if cd[s] >= 0:
                q = bool(dis[s] and (t - s) * W < 5e5); sh[s:t] = q
                mb.setdefault((int(cd[s]), q), np.zeros(len(L)))[j] += (t - s) * W / 1e6
        i = np.flatnonzero(ch == k); p = np.minimum(po[i] // W, n - 1); code[i, j] = cd[p]; short[i, j] = sh[p]
agreed = np.select([code == 0, code == 1111, code == 2222], [0, 1, 2], -1)
P = c.teosinte_site_prob(r, x, agreed, allaf, np.array([str(info.donor[l]) for l in L])); use = P >= .05
O = ((x > 0) & use) * 1.; E = P * (1 - .5 ** d) * (d > 0) * use
fu, fk = np.unique([str(info.f1[l]) for l in L], return_inverse=True); nf = len(fu); one = np.ones(nf)
OE = {k: [np.bincount(fk, (z * ((code == k[0]) & (short == k[1]))).sum(0), nf) for z in (O, E)] for k in mb}
MB = {k: np.bincount(fk, v, nf) for k, v in mb.items()}; tot = sum(v.sum() for v in MB.values())


def wrong(wt, which):
    ref = [(OE[z, False][0] @ wt) / max(OE[z, False][1] @ wt, 1e-9) for z in (0, 1111, 2222)]; out = dict.fromkeys(KS, 0.); agg = {}
    for k in MB:
        s = (k[0] // 1000, k[0] // 100 % 10, k[0] // 10 % 10, k[0] % 10)
        if len(set(s)) == 1 or (which != "all" and (which == "short") != k[1]):
            continue
        z = agg.setdefault((*s[:3], k[1]), [0, 0, {}]); z[0] += OE[k][0] @ wt; z[1] += OE[k][1] @ wt; z[2][s[3]] = z[2].get(s[3], 0) + MB[k] @ wt
    for s, (o, e, m) in agg.items():
        st = sorted(set(s[:3])) if len(set(s[:3])) > 1 else sorted(set(list(s[:3]) + list(m))); lo, hi = st[0], st[-1]
        pi = np.clip((o / e - ref[lo]) / (ref[hi] - ref[lo]), 0, 1) if e >= 1 else .5; T = sum(m.values())
        f = lambda q: 1 - pi if q == hi else pi if q == lo else 1
        for k, q in zip(KS[:3], s[:3]):
            out[k] += T * f(q)
        out["comb"] += sum(v * f(q) for q, v in m.items())
    return out


g = np.random.default_rng(4); rows = []; lab = {"long": "0.5 Mb or more", "short": "under 0.5 Mb", "all": "all lengths"}
for which in ("long", "short", "all"):
    o = wrong(one, which); bs = pd.DataFrame([wrong(g.multinomial(nf, one / nf).astype(float), which) for _ in range(1000)])
    for k in KS:
        rows.append((lab[which], k, 100 * o[k] / tot, *(np.percentile(bs[k], [2.5, 97.5]) * 100 / tot), o[k] / len(L)))
    for u, v in (("snp", "bc1"), ("fix1", "bc1"), ("comb", "bc1")):
        rows.append((lab[which], f"{u} minus {v}", 100 * (o[u] - o[v]) / tot, *(np.percentile(bs[u] - bs[v], [2.5, 97.5]) * 100 / tot), (o[u] - o[v]) / len(L)))
Z = pd.DataFrame(rows, columns=["stretches", "calls", "pct_genome_wrong", "low95", "high95", "wrong_Mb_per_line"]).round(3)
Z.to_csv(f"{a.out}/error_rates_all_lengths.tsv", sep="\t", index=False); print(Z.to_string())
