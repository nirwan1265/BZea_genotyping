"""Score each pool's windows and run the HMM over a grid of switch rates (rho) and per-pool scales (a).

Score: r = (the pool's count of the window's B73 single-copy k-mers) / (what B73 controls at the pool's depth find):
the controls (each normalised to its median window) are fitted to the pool by non-negative least squares, refitted
without windows below 1 - cut_sigma * sigma until stable, and r is divided by its median over the kept windows.
A control is never part of its own reference.

DONOR level d_w per taxon and window: the mean of the taxon's assemblies (share of the window's B73 k-mers present in
them), or a level learned from pools (`kintro levels`, --levels). With informative k-mers (`kintro choose`,
--informative), windows chosen for a taxon use the counts of the taxon's informative k-mers and the level and spread
learned from its pools.

Output per pool: <out>/<SAMPLE>.npz with rho_grid, loglik (per rho, at the best scale), par_best (best scale per rho),
states_R1 (most likely state per window for each rho; -1 = window not scored), states_R (hysteresis), r, ok, sigma,
lam, taxon, role and a few bookkeeping fields. `kintro collect` picks rho and writes the calls.
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import nnls

from . import io
from .emission import emission_ll, seg_fractions
from .hmm import decode_hysteresis, forward_backward, haldane_theta

DEFAULTS = dict(rho_grid="0.25,0.5,1,1.5,2,3,4,8", scale_grid="0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4,1.6,1.8",
                const_d_grid="0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8", plants="3,4,5,6", prior="0.844,0.0625,0.094",
                cut_sigma=2.0, min_b73_kmers=2000.0, eps=0.02, rigidity=3, d_spread=True, d_spread_half=5,
                min_new=200.0)


class Setup:
    """Everything shared by all pools of a run: windows, controls, DONOR levels and spreads, genetic positions."""

    def __init__(self, pools_tsv, win_dir, ref_dir, assemblies, map_dir, level_dir="", fix_dir="", new_win_dir="",
                 new_ref_dir="", d_spread=True, d_spread_half=5, min_b73_kmers=2000.0, min_new=200.0, log=print):
        self.win_dir, self.min_b73, self.min_new, self.log = win_dir, min_b73_kmers, min_new, log
        self.fix_dir, self.new_win_dir, self.new_ref_dir = fix_dir, new_win_dir, new_ref_dir
        self.role, self.group = io.read_pools(pools_tsv)
        self.controls = [s for s in self.role if self.role[s] == "control" and os.path.exists(f"{win_dir}/{s}.tsv.gz")]
        if len(self.controls) < 3:
            sys.exit(f"need >= 3 B73 controls with windows in {win_dir}, found {len(self.controls)}")
        self.chrom, self.start, self.B = io.read_windows(f"{ref_dir}/B73.tsv.gz")
        B = self.B
        taxon_asm = {}
        for item in assemblies.split(","):
            name, tax = item.split(":")[:2]
            _c, _s, obs = io.read_windows(f"{ref_dir}/{name}.tsv.gz")
            taxon_asm.setdefault(tax, []).append(obs / np.maximum(B, 1))
        self.d_tax = {t: np.mean(v, axis=0) for t, v in taxon_asm.items()}
        if level_dir:
            for t in list(self.d_tax):
                p = f"{level_dir}/{t}.npy"
                if os.path.exists(p):
                    lv = np.load(p).astype(float)
                    if len(lv) != len(B):
                        sys.exit(f"{p}: {len(lv)} windows, expected {len(B)}")
                    log(f"{t}: DONOR level from {p} (mean change vs assemblies {np.mean(lv - self.d_tax[t]):+.4f})")
                    self.d_tax[t] = lv
        self.d_all = np.mean([v for vs in taxon_asm.values() for v in vs], axis=0)
        self.tau_tax = {}
        if d_spread:
            okB = B >= min_b73_kmers
            for t, v in taxon_asm.items():
                if len(v) < 2:
                    self.tau_tax[t] = np.zeros(len(B)); continue
                var = np.var(np.vstack(v), axis=0, ddof=1) * (1 + 1 / len(v))
                var = np.where(okB, var, np.nan); k = d_spread_half; sm = np.empty(len(B))
                for i in range(len(B)):
                    w = var[max(0, i - k): i + k + 1]
                    sm[i] = np.nanmean(w) if np.isfinite(w).any() else 0.0
                self.tau_tax[t] = np.sqrt(sm)
            widest = max(self.tau_tax, key=lambda t: np.nanmean(self.tau_tax[t]))
            self.tau_tax["__control__"] = self.tau_tax[widest]
            log("DONOR-level spread (tau) per taxon: " + ", ".join(
                f"{t} {np.mean(v):.3f}" for t, v in self.tau_tax.items() if t != "__control__") + f" | controls use {widest}")
        self.C = {s: self.load(f"{win_dir}/{s}.tsv.gz") for s in self.controls}
        self.Cn = {s: v / np.median(v) for s, v in self.C.items()}
        maps = {c: io.read_map(f"{map_dir}/{c}.map") for c in np.unique(self.chrom)}
        self.cm = np.array([io.interp_cm(*maps[c], int(p) + 50000) for c, p in zip(self.chrom, self.start)])
        self._fix = {}

    def load(self, path):
        c, st, o = io.read_windows(path)
        if len(o) != len(self.B) or not (st == self.start).all() or not (c == self.chrom).all():
            sys.exit(f"{path}: windows do not match the reference windows (B73.tsv.gz)")
        return o

    def fix_for(self, tax):
        """Informative-k-mer context of a taxon, or None (all B73 k-mers everywhere)."""
        if not self.fix_dir:
            return None
        if tax in self._fix:
            return self._fix[tax]
        f, ctx = f"{self.fix_dir}/{tax}.npz", None
        if os.path.exists(f):
            with np.load(f, allow_pickle=True) as z:
                use = z["use_new"].astype(bool); lev = z["level_hmm"].astype(float); tau = z["tau_hmm"].astype(float)
            if len(use) != len(self.B):
                sys.exit(f"{f}: {len(use)} windows, expected {len(self.B)}")
            ctl = {s: f"{self.new_win_dir}/{tax}/{s}.tsv.gz" for s in self.controls}
            if use.any() and all(os.path.exists(p) for p in ctl.values()):
                Bn = self.load(f"{self.new_ref_dir}/B73_inf_{tax}.tsv.gz")
                Bh = np.where(use, Bn, self.B)
                Ch = {s: np.where(use, self.load(p), self.C[s]) for s, p in ctl.items()}
                minB = np.where(use, self.min_new, self.min_b73)
                Cq = {s: v / np.maximum(Bh, 1) for s, v in Ch.items()}
                Cq = {s: v / np.median(v[Bh >= minB]) for s, v in Cq.items()}
                ctx = dict(use=use, B=Bh, minB=minB, Cn={s: v / np.median(v) for s, v in Ch.items()}, Cq=Cq,
                           level=np.where(use, np.nan_to_num(lev, nan=0.5), np.nan),
                           tau=np.where(use, np.nan_to_num(tau, nan=0.0), np.nan))
                self.log(f"{tax}: informative k-mers in {int(use.sum())} windows ({100 * use.mean():.1f}%)")
            else:
                self.log(f"{tax}: informative k-mers not used ({'no chosen windows' if not use.any() else 'controls lack informative counts'})")
        self._fix[tax] = ctx
        return ctx


def score_pool(O, X, Bp, minB, ok_ctrl, cut_sigma):
    """r and the pool's noise sigma: fit the controls X (windows x controls, each / its median) to the pool."""
    N = O / np.median(O)
    ok = ok_ctrl
    keep = ok.copy()
    for _ in range(8):
        b, _ = nnls(X[keep], N[keep]); fit = X @ b
        r_all = N / np.where(fit > 0, fit, np.nan)
        sig = 1.4826 * np.nanmedian(np.abs(r_all[keep] - 1))
        new = ok & (r_all > 1 - cut_sigma * sig)
        if (new == keep).all():
            break
        keep = new
    r = r_all / np.nanmedian(r_all[keep])
    sig_p = 1.4826 * np.nanmedian(np.abs(r[keep] - 1))
    return r, sig_p


def call_pool(S, su, out_dir, rho_grid, scale_grid, const_grid, plants, prior, cut_sigma=2.0, eps=0.02, rigidity=3,
              d_spread=True, log=print):
    """Run one pool; writes <out_dir>/<S>.npz and returns a one-line summary."""
    fs, fw = seg_fractions(plants)
    if not os.path.exists(f"{su.win_dir}/{S}.tsv.gz"):
        log(f"{S}: no window counts"); return None
    O = su.load(f"{su.win_dir}/{S}.tsv.gz")
    tax, role = su.group.get(S, "NA"), su.role.get(S, "NA")
    fx = su.fix_for(tax) if role == "donor" else None
    if fx is not None:
        pn = f"{su.new_win_dir}/{tax}/{S}.tsv.gz"
        if os.path.exists(pn):
            O = np.where(fx["use"], su.load(pn), O)
        else:
            log(f"{S}: no informative-k-mer counts, all B73 k-mers used"); fx = None
    Bp, CnP, minB = (fx["B"], fx["Cn"], fx["minB"]) if fx is not None else (su.B, su.Cn, su.min_b73)
    refs = [s for s in su.controls if s != S]
    X = np.vstack([CnP[s] for s in refs]).T
    Rm = np.median(X, axis=1)
    spread = np.median(np.abs(X / np.where(Rm > 0, Rm, 1)[:, None] - 1), axis=1) * 1.4826
    if fx is None:
        ok = (Bp >= minB) & (Rm > 0.2) & np.isfinite(spread)
    else:
        Rq = np.median(np.vstack([fx["Cq"][s] for s in refs]), axis=0)
        ok = (Bp >= minB) & np.where(fx["use"], Rq > 0.2, Rm > 0.2) & np.isfinite(spread)
    r, sig_p = score_pool(O, X, Bp, minB, ok, cut_sigma)
    wscale = np.clip(spread / np.nanmedian(spread[ok]), 0.5, 3)
    frac = np.median(O[ok] / Bp[ok]); lam = -math.log(max(1e-6, 1 - min(frac, 0.99)))
    if tax in su.d_tax:
        dw0, grid, kind = su.d_tax[tax], scale_grid, "assembly_scale"
    elif role == "control":
        dw0, grid, kind = su.d_all, scale_grid, "assembly_scale"
    else:
        dw0, grid, kind = None, const_grid, "constant_d"
    sig_w = sig_p * wscale
    tau0 = None
    if d_spread and kind == "assembly_scale":
        tau0 = su.tau_tax.get(tax) if tax in su.tau_tax else su.tau_tax["__control__"]
    if fx is not None and kind == "assembly_scale":
        dw0 = np.where(fx["use"], fx["level"], dw0)
        if tau0 is not None:
            tau0 = np.where(fx["use"], fx["tau"], tau0)
    em = []
    for par in grid:
        dw = np.clip(par * dw0 if dw0 is not None else np.full(len(su.B), par), 0.01, 0.95)
        tau = None if tau0 is None else np.where(ok, par * tau0, 0.0)
        em.append(emission_ll(np.where(ok, r, 1.0), np.where(ok, sig_w, 1.0), dw, lam, fs, fw, eps, tau))
    em = np.stack(em)                                                            # (P, W, 3)
    W = len(su.B)
    LL = np.zeros((len(rho_grid), len(grid)))
    states = {}
    for c in np.unique(su.chrom):
        idx = np.where((su.chrom == c) & ok)[0]
        if len(idx) == 0:
            continue
        th = np.array([0.0] + [haldane_theta(max(0.0, (su.cm[idx[k]] - su.cm[idx[k - 1]]) / 100.0)) for k in range(1, len(idx))])
        ll, st = forward_backward(em[:, idx, :], th, prior, rho_grid)
        LL += ll; states[c] = (idx, st)
    jbest = np.argmax(LL, axis=1)
    ll_best = LL[np.arange(len(rho_grid)), jbest]
    par_best = np.array([grid[j] for j in jbest], float)
    st1 = np.full((len(rho_grid), W), -1, np.int8); stR = np.full((len(rho_grid), W), -1, np.int8)
    for c, (idx, st) in states.items():
        for i in range(len(rho_grid)):
            mx = st[i, jbest[i]]
            st1[i, idx] = mx
            stR[i, idx] = decode_hysteresis(mx.tolist(), rigidity)
    np.savez_compressed(f"{out_dir}/{S}.npz", rho_grid=np.array(rho_grid, float), loglik=ll_best, par_best=par_best,
                        param_kind=kind, states_R1=st1, states_R=stR, rigidity=rigidity, r=r.astype(np.float32), ok=ok,
                        sigma=sig_p, lam=lam, taxon=tax, role=role, d_spread=bool(tau0 is not None),
                        informative_windows=int(fx["use"].sum()) if fx is not None else 0)
    jb = int(np.argmax(ll_best)); v = st1[jb][st1[jb] >= 0]
    msg = (f"{S} ({tax}): informative windows {int(fx['use'].sum()) if fx is not None else 0} | sigma {sig_p:.3f} | "
           f"best rho for this pool {rho_grid[jb]:g} | {kind} {par_best[jb]:g} | SEG {100 * np.mean(v == 1):.2f}% "
           f"DONOR {100 * np.mean(v == 2):.2f}%")
    log(msg)
    return msg


def floats(s):
    return [float(x) for x in str(s).split(",")]
