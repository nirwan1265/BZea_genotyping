"""Learn each window's DONOR level from all pools of a taxon at once (no calls used).

In each window the scores r of a taxon's pools are a mixture of three groups that share the window's level d
(a = the pool's fitted scale, lam = its k-mer coverage, s = its noise x the window's noise factor):
    B73   : r ~ N(1, s)
    SEG   : r ~ N(a d + (1 - a d) g(f), s),  f = k / 2n, k ~ Binomial(2n, 1/2), k = 1..2n-1
    DONOR : r ~ N(a d, s)
    + outliers (uniform 0-2)
d is chosen on a grid by maximum likelihood, with the window's three mixing weights fitted by EM at each d. The
estimate is shrunk towards the assembly level by the evidence: n = expected number of introgressed pools in the
window, level = (n d_hat + k d_assembly) / (n + k); windows with few introgressed pools keep the assembly level.
Input: a `kintro call` run with assembly levels and its `kintro collect` rho. Output: <TAXON>.npy (one level per
window; `kintro call --levels`), levels_<TAXON>.tsv.gz and summary.tsv.
"""
import collections
import glob
import gzip
import math
import os

import numpy as np

from . import io


def _best_rho(rho_file):
    with open(rho_file) as f:
        cols = f.readline().rstrip("\n").split("\t"); rows = [l.rstrip("\n").split("\t") for l in f]
    iL = cols.index("ALL") if "ALL" in cols else 1
    return float(max(rows, key=lambda r: float(r[iL]))[cols.index("RHO")])


def _npdf(x, m, s):
    return np.exp(-0.5 * ((x - m) / s) ** 2) / (s * 2.5066282746)


def learn_levels(hmm_dir, rho_file, ref_dir, assemblies, out_dir, taxa=None, plants=6, noisy_sigma=0.15, k=5.0,
                 d_grid="0.02:0.95:0.01", eps=0.02, em_iter=15, chunk=1500, log=print):
    os.makedirs(out_dir, exist_ok=True)
    rho = _best_rho(rho_file)
    _c, _s, B = io.read_windows(f"{ref_dir}/B73.tsv.gz")
    d_asm = collections.defaultdict(list)
    for item in assemblies.split(","):
        name, tax = item.split(":")[:2]
        d_asm[tax].append(io.read_windows(f"{ref_dir}/{name}.tsv.gz")[2] / np.maximum(B, 1))
    d_asm = {t: np.mean(v, axis=0) for t, v in d_asm.items()}
    taxa = taxa or sorted(d_asm)
    N2 = 2 * plants; K = np.arange(1, N2)
    wk = np.array([math.comb(N2, x) for x in K], float); wk /= wk.sum()
    lo, hi, st = (float(x) for x in d_grid.split(":"))
    DG = np.round(np.arange(lo, hi + 1e-9, st), 4)
    pools = collections.defaultdict(list)
    for f in sorted(glob.glob(f"{hmm_dir}/*.npz")):
        with np.load(f, allow_pickle=True) as z:
            if str(z["role"]) != "donor" or float(z["sigma"]) > noisy_sigma:
                continue
            t = str(z["taxon"])
            if t not in taxa:
                continue
            j = int(np.argmin(np.abs(z["rho_grid"] - rho)))
            pools[t].append((z["r"].astype(np.float32), z["ok"].astype(bool), float(z["par_best"][j]), float(z["lam"]),
                             float(z["sigma"])))
    summ = []
    for t in taxa:
        P = pools.get(t, [])
        if not P:
            log(f"{t}: no pools"); continue
        R = np.vstack([p[0] for p in P]).astype(float)
        OK = np.vstack([p[1] for p in P]) & np.isfinite(R)
        A = np.array([p[2] for p in P])[:, None]; LAM = np.array([p[3] for p in P]); SIG = np.array([p[4] for p in P])[:, None]
        G = (1 - np.exp(-(1 - K[None, :] / N2) * LAM[:, None])) / (1 - np.exp(-LAM[:, None]))
        W = R.shape[1]
        with np.errstate(invalid="ignore", all="ignore"):
            Z = np.where(OK & (np.abs(R - 1) < 4 * SIG), (R - 1) / SIG, np.nan)
            wf = np.clip(1.4826 * np.nanmedian(np.abs(Z), axis=0), 0.5, 3)
        wf = np.where(np.isfinite(wf), wf, 1.0)
        best_d = d_asm[t].copy(); n_intro = np.zeros(W); gain = np.zeros(W)

        def fit_at(levels_row, r0, ok, s, fB):
            ad = np.clip(A * levels_row, 0.01, 0.95)
            fD = (1 - eps) * _npdf(r0, ad, s) + eps / 2
            mu = ad[:, :, None] + (1 - ad[:, :, None]) * G[:, None, :]
            fS = (1 - eps) * np.sum(wk[None, None, :] * _npdf(r0[:, :, None], mu, s[:, :, None]), axis=2) + eps / 2
            pi = np.tile(np.array([0.85, 0.06, 0.09])[:, None], (1, r0.shape[1]))
            resp = None
            for _ in range(em_iter):
                num = np.stack([pi[0] * fB, pi[1] * fS, pi[2] * fD])
                resp = np.where(ok, num / num.sum(0), 0.0)
                pi = np.clip(resp.sum(1) / np.maximum(ok.sum(0), 1), 1e-4, None); pi /= pi.sum(0)
            ll = np.where(ok, np.log(pi[0] * fB + pi[1] * fS + pi[2] * fD), 0.0).sum(0)
            return ll, resp

        for c0 in range(0, W, chunk):
            sl = slice(c0, min(W, c0 + chunk))
            r = R[:, sl]; ok = OK[:, sl]; s = SIG * wf[None, sl]
            r0 = np.where(ok, r, 1.0)
            fB = (1 - eps) * _npdf(r0, 1.0, s) + eps / 2
            bestll = np.full(r.shape[1], -np.inf); bd = np.full(r.shape[1], np.nan); bn = np.zeros(r.shape[1])
            for d in DG:
                ll, resp = fit_at(d, r0, ok, s, fB)
                better = ll > bestll
                bestll[better] = ll[better]; bd[better] = d
                bn[better] = (resp[1] + resp[2]).sum(0)[better]
            ll0, _ = fit_at(d_asm[t][None, sl], r0, ok, s, fB)
            fit = np.where(np.isfinite(bd), bd, d_asm[t][sl])
            best_d[sl] = (bn * fit + k * d_asm[t][sl]) / (bn + k)
            n_intro[sl] = bn; gain[sl] = bestll - ll0
        best_d = np.clip(best_d, 0.01, 0.95)
        np.save(f"{out_dir}/{t}.npy", best_d.astype(np.float32))
        with gzip.open(f"{out_dir}/levels_{t}.tsv.gz", "wt") as f:
            f.write("window\tassembly_level\tpool_level\tintrogressed_pools\tloglik_gain\n")
            for i in range(W):
                f.write(f"{i}\t{d_asm[t][i]:.4f}\t{best_d[i]:.4f}\t{n_intro[i]:.1f}\t{gain[i]:.2f}\n")
        diff = best_d - d_asm[t]; used = n_intro >= 3
        summ.append({"taxon": t, "pools": len(P), "windows": W, "windows_with_>=3_introgressed_pools": int(used.sum()),
                     "median_change": round(float(np.median(diff[used])), 4) if used.any() else 0,
                     "windows_raised_>0.05": int((diff > 0.05).sum()), "windows_lowered_>0.05": int((diff < -0.05).sum())})
        log(str(summ[-1]))
    with open(f"{out_dir}/summary.tsv", "w") as f:
        keys = list(summ[0].keys()) if summ else []
        f.write("\t".join(keys) + "\n")
        for s_ in summ:
            f.write("\t".join(str(s_[x]) for x in keys) + "\n")
    log(f"wrote {out_dir}")
