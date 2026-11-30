"""Emission probabilities of a window's score r under each pool state.

  B73   : r ~ Normal(1, sigma_w)
  DONOR : r ~ Normal(d_w, sqrt(sigma_w^2 + tau_w^2))
  SEG   : the pool of n plants from a segregating family carries k donor copies, k ~ Binomial(2n, 1/2), k = 1..2n-1,
          so its donor fraction is f = k / 2n. k-mers the donor lacks come only from the B73 part of the pool, which
          finds them g(f) = (1 - exp(-(1 - f) lam)) / (1 - exp(-lam)) times as often as a B73 pool (lam = the pool's
          k-mer coverage). r ~ Normal(d_w + (1 - d_w) g(f), sqrt(sigma_w^2 + (tau_w (1 - g(f)))^2)), averaged over f.
  Every state: a share eps of windows are outliers, uniform on 0-2.
d_w (the DONOR level) already includes the pool's scale a; tau_w is the uncertainty of the level.
"""
import math

import numpy as np


def seg_fractions(plants):
    """Donor fractions f = k / 2n of a SEG pool and their weights: k ~ Binomial(2n, 1/2), k = 1..2n-1, averaged with
    equal weight over the plant numbers n in `plants`."""
    w = {}
    for n in plants:
        tot = sum(math.comb(2 * n, k) for k in range(1, 2 * n))
        for k in range(1, 2 * n):
            f = round(k / (2 * n), 6)
            w[f] = w.get(f, 0.0) + math.comb(2 * n, k) / tot / len(plants)
    fs = np.array(sorted(w))
    return fs, np.array([w[f] for f in fs])


def norm_logpdf(x, m, s):
    return -0.5 * ((x - m) / s) ** 2 - np.log(s) - 0.9189385332


def detection(f, lam):
    """g(f): how often a pool with donor fraction f finds a k-mer the donor lacks, relative to a B73 pool."""
    return (1 - np.exp(-(1 - np.asarray(f)) * lam)) / (1 - math.exp(-lam))


def emission_ll(r, sig, dw, lam, fs, fw, eps, tau=None):
    """log P(r | state) per window, shape (windows, 3), columns B73, SEG, DONOR."""
    out = math.log(eps / 2.0)
    mix = lambda lp: np.logaddexp(math.log(1 - eps) + lp, out)
    tau = np.zeros_like(r) if tau is None else tau
    lB = mix(norm_logpdf(r, 1.0, sig))
    lD = mix(norm_logpdf(r, dw, np.sqrt(sig ** 2 + tau ** 2)))
    g = detection(fs, lam)
    mu = dw[:, None] + (1 - dw[:, None]) * g[None, :]
    sS = np.sqrt(sig[:, None] ** 2 + (tau[:, None] * (1 - g[None, :])) ** 2)
    lS = np.log(np.sum(fw[None, :] * np.exp(norm_logpdf(r[:, None], mu, sS)), axis=1) + 1e-300)
    return np.vstack([lB, mix(lS), lD]).T
