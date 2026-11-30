"""Choose, per taxon and window, between all B73 single-copy k-mers and the taxon's informative k-mers (B73 k-mers
found in none of its assemblies), and set the DONOR level and spread of the windows that switch.

Where the donor keeps most of B73's k-mers, DONOR and SEG pools score almost the same with all k-mers: the shared
k-mers are found in every pool and add noise, not signal. Every pool and control is scored both ways (the same
normalisation as `kintro call`); per window, with the current calls as labels:
  noise    = robust SD of r - 1 over the controls (each scored against the others) and the pools called B73 there
  level    = median r over pools called DONOR there (tracts >= 2 Mb); needs >= min_pools such pools
  contrast = (1 - level) x g(1/2) / noise      (g = the detection curve at the taxon's median coverage)
A window switches when B73 has >= min_new informative k-mers there, both contrasts can be measured and
contrast_informative >= gain x contrast_all. The assemblies have none of the informative k-mers, so in switched
windows the level (divided by the taxon's median scale) and its spread between pools come from the pools called DONOR.
Output: <TAXON>.npz (use_new, level_hmm, tau_hmm, contrast_old, contrast_new; read by `kintro call --informative`)
and choice_<TAXON>.tsv.gz.
"""
import csv
import gzip
import math
import os
import warnings

import numpy as np
from scipy.optimize import nnls

from . import io
from .levels import _best_rho


def _aligned(path, CH, ST):
    c, s, o = io.read_windows(path)
    if len(o) == len(ST) and (s == ST).all() and (c == CH).all():
        return o
    idx_of = {(ci, si): i for i, (ci, si) in enumerate(zip(CH, ST))}
    out = np.zeros(len(ST))
    for ci, si, oi in zip(c, s, o):
        j = idx_of.get((ci, si))
        if j is not None:
            out[j] = oi
    return out


def _scores(obs, ctrl_obs, B, min_k, by_share, cut=2.0):
    N = obs / np.median(obs[obs > 0])
    X = np.vstack([c / np.median(c[c > 0]) for c in ctrl_obs]).T
    if by_share:
        Q = np.vstack([c / np.maximum(B, 1) for c in ctrl_obs]).T
        Rm = np.median(Q / np.median(Q[B >= min_k], axis=0)[None, :], axis=1)
    else:
        Rm = np.median(X, axis=1)
    ok = (B >= min_k) & (Rm > 0.2)
    keep = ok.copy(); r = np.full(len(obs), np.nan)
    for _ in range(8):
        b, _ = nnls(X[keep], N[keep]); fit = X @ b
        r = N / np.where(fit > 0, fit, np.nan)
        sig = 1.4826 * np.nanmedian(np.abs(r[keep] - 1))
        new = ok & (r > 1 - cut * sig)
        if (new == keep).all():
            break
        keep = new
    r = r / np.nanmedian(r[keep])
    return np.where(ok, r, np.nan).astype(np.float32)


def choose(taxon, pools_tsv, win_dir, ref_dir, inf_win_dir, inf_ref_dir, hmm_dir, rho_file, tracts, out_dir,
           min_old=2000.0, min_new=200.0, min_pools=5, gain=1.2, noisy_sigma=0.15, smooth=5, log=print):
    warnings.simplefilter("ignore", RuntimeWarning)
    os.makedirs(out_dir, exist_ok=True)
    T = taxon
    CH, ST, Bold = io.read_windows(f"{ref_dir}/B73.tsv.gz")
    W = len(Bold)
    Bnew = _aligned(f"{inf_ref_dir}/B73_inf_{T}.tsv.gz", CH, ST)
    NEWD = f"{inf_win_dir}/{T}"
    role, group = io.read_pools(pools_tsv)
    ctrl = [s for s in role if role[s] == "control" and os.path.exists(f"{win_dir}/{s}.tsv.gz") and os.path.exists(f"{NEWD}/{s}.tsv.gz")]
    if len(ctrl) < 5:
        raise SystemExit(f"{T}: only {len(ctrl)} controls with informative counts in {NEWD}; need >= 5")
    donors = [s for s in role if role[s] == "donor" and group[s] == T
              and os.path.exists(f"{NEWD}/{s}.tsv.gz") and os.path.exists(f"{win_dir}/{s}.tsv.gz")]
    rho = _best_rho(rho_file)
    info = {}
    for s in donors:
        p = f"{hmm_dir}/{s}.npz"
        if os.path.exists(p):
            with np.load(p, allow_pickle=True) as z:
                j = int(np.argmin(np.abs(z["rho_grid"] - rho)))
                info[s] = (float(z["lam"]), float(z["par_best"][j]), float(z["sigma"]))
    use_pools = [s for s in donors if s in info and info[s][2] <= noisy_sigma]
    lam = float(np.median([info[s][0] for s in use_pools])) if use_pools else 0.8
    scale = float(np.median([info[s][1] for s in use_pools])) if use_pools else 1.0
    g = (1 - math.exp(-0.5 * lam)) / (1 - math.exp(-lam))
    log(f"{T}: {len(use_pools)} pools, {len(ctrl)} controls; rho {rho:g}, median coverage {lam:.3f}, median scale {scale:.2f}")
    mid = ST + 50000
    chr_idx = {c: np.where(CH == c)[0] for c in np.unique(CH)}
    lab = {s: np.full(W, -1, np.int8) for s in use_pools}
    with gzip.open(tracts, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["SAMPLE"] not in lab:
                continue
            ii = chr_idx.get(r["CHROM"])
            if ii is None:
                continue
            s0, e0 = int(r["START"]), int(r["END"])
            m = mid[ii]; lo, hi = np.searchsorted(m, s0), np.searchsorted(m, e0)
            code = {"B73": 0, "SEG": 1, "DONOR": 2}.get(r["STATE"], -1)
            if code == 2 and (e0 - s0) < 2e6:
                code = -1
            lab[r["SAMPLE"]][ii[lo:hi]] = code
    out = {}
    for kind, B, dirn, mink in (("old", Bold, win_dir, min_old), ("new", Bnew, NEWD, min_new)):
        C = [_aligned(f"{dirn}/{c}.tsv.gz", CH, ST) for c in ctrl]
        bs = kind == "new"
        CR = np.vstack([_scores(C[i], [c for j, c in enumerate(C) if j != i], B, mink, bs) for i in range(len(C))])
        R = np.vstack([_scores(_aligned(f"{dirn}/{s}.tsv.gz", CH, ST), C, B, mink, bs) for s in use_pools])
        L = np.vstack([lab[s] for s in use_pools])
        B73r = np.vstack([np.where(L == 0, R, np.nan), CR])
        nb = np.isfinite(B73r).sum(0)
        noise = np.where(nb >= 5, 1.4826 * np.nanmedian(np.abs(B73r - 1), axis=0), np.nan)
        D = np.where(L == 2, R, np.nan); nd = np.isfinite(D).sum(0)
        level = np.where(nd >= min_pools, np.nanmedian(D, axis=0), np.nan)
        sdD = np.where(nd >= min_pools, 1.4826 * np.nanmedian(np.abs(D - level[None, :]), axis=0), np.nan)
        out[kind] = dict(noise=noise, level=level, sdD=sdD, contrast=(1 - level) * g / noise, nd=nd)
        log(f"{T} {'all B73 k-mers' if kind == 'old' else 'informative k-mers'}: contrast measured in "
            f"{int(np.isfinite(out[kind]['contrast']).sum())} of {W} windows, median {np.nanmedian(out[kind]['contrast']):.2f}")
    co, cn = out["old"]["contrast"], out["new"]["contrast"]
    use = (Bnew >= min_new) & np.isfinite(co) & np.isfinite(cn) & (out["new"]["level"] < 0.95) & (cn >= gain * co)
    lev_hmm = np.where(use, np.clip(out["new"]["level"], 0.01, 0.95) / scale, np.nan)
    tau2 = np.where(use, np.maximum(0.0, out["new"]["sdD"] ** 2 - out["new"]["noise"] ** 2), np.nan)
    tau = np.full(W, np.nan)
    for i in np.where(use)[0]:
        w = tau2[max(0, i - smooth): i + smooth + 1]; tau[i] = math.sqrt(np.nanmean(w)) / scale
    np.savez_compressed(f"{out_dir}/{T}.npz", use_new=use, level_hmm=lev_hmm.astype(np.float32), tau_hmm=tau.astype(np.float32),
                        contrast_old=co.astype(np.float32), contrast_new=cn.astype(np.float32), chrom=CH, start=ST)
    with gzip.open(f"{out_dir}/choice_{T}.tsv.gz", "wt") as f:
        f.write("chr\tstart\tB73_kmers_all\tB73_kmers_informative\tdonor_pools\tcontrast_all\tcontrast_informative\tuse_informative\tlevel_hmm\ttau_hmm\n")
        for i in range(W):
            f.write(f"{CH[i]}\t{ST[i]}\t{int(Bold[i])}\t{int(Bnew[i])}\t{out['new']['nd'][i]}\t{co[i]:.2f}\t{cn[i]:.2f}\t"
                    f"{int(use[i])}\t{lev_hmm[i]:.3f}\t{tau[i]:.3f}\n")
    meas = np.isfinite(co)
    log(f"{T}: {int(use.sum())} windows switch to informative k-mers ({100 * use.sum() / max(1, meas.sum()):.1f}% of measured windows)")
    return int(use.sum())
