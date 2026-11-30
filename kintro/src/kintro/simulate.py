"""Simulate a small data set in kintro's input formats, with the true state of every window, for testing and the demo.

The design follows the method's assumptions, with the twist that makes the real problem hard: the pools' donor plants
are not the assembly plants, so their DONOR level differs from the assembly mean window by window, and in some
windows the donor keeps most of B73's k-mers (low contrast between SEG and DONOR).

Layout of out_dir:
  pools.tsv                                SAMPLE ROLE GROUP
  windows/<SAMPLE>.tsv.gz                  seqname start end observed_kmers (all B73 single-copy k-mers)
  reference/B73.tsv.gz, <ASSEMBLY>.tsv.gz  B73's own count and each assembly's count of B73 k-mers per window
  maps/<chr>.map                           bp  cM
  informative/sets/B73_inf_<TAXON>.tsv.gz  B73's count of the taxon's informative k-mers
  informative/windows/<TAXON>/<SAMPLE>.tsv.gz
  truth/states.tsv.gz                      SAMPLE CHROM START STATE (true state per window)
  assemblies.txt                           NAME:TAXON,... (for --assemblies)
"""
import gzip
import math
import os

import numpy as np


def _write_windows(path, chrom, start, obs, window):
    with gzip.open(path, "wt") as f:
        f.write("seqname\tstart\tend\tobserved_kmers\n")
        for c, s, o in zip(chrom, start, obs):
            f.write(f"{c}\t{s}\t{s + window}\t{int(round(max(o, 0)))}\n")


def _states(rng, n_win, switch, prior):
    prior = np.asarray(prior, float) / np.sum(prior)
    st = np.empty(n_win, np.int8); frac = np.zeros(n_win)
    s = rng.choice(3, p=prior)
    k = rng.binomial(12, 0.5)
    while k in (0, 12):
        k = rng.binomial(12, 0.5)
    for i in range(n_win):
        if i > 0 and rng.random() < switch:
            p = np.array(prior, float); p[s] = 0; p /= p.sum(); s = rng.choice(3, p=p)
            k = rng.binomial(12, 0.5)
            while k in (0, 12):
                k = rng.binomial(12, 0.5)
        st[i] = s
        frac[i] = (0.0, k / 12, 1.0)[s]
    return st, frac


def simulate(out_dir, seed=1, n_chr=4, win_per_chr=300, window=100000, taxa=(("TaxA", 2), ("TaxB", 1)),
             pools_per_taxon=24, n_controls=10, noise=0.06, switch=0.004, prior=(0.844, 0.0625, 0.094)):
    rng = np.random.default_rng(seed)
    for sub in ("windows", "reference", "maps", "informative/sets", "truth"):
        os.makedirs(f"{out_dir}/{sub}", exist_ok=True)
    chrom = np.repeat([f"chr{i + 1}" for i in range(n_chr)], win_per_chr)
    start = np.tile(np.arange(win_per_chr) * window, n_chr)
    W = len(chrom)
    B = rng.integers(8000, 40000, W).astype(float)
    bias = np.exp(rng.normal(0, 0.10, W))                                   # window detectability, shared by all samples
    _write_windows(f"{out_dir}/reference/B73.tsv.gz", chrom, start, B, window)
    for i in range(n_chr):
        L = win_per_chr * window
        with open(f"{out_dir}/maps/chr{i + 1}.map", "w") as f:
            f.write("bp\tcM\n")
            for bp in np.linspace(0, L, 21):
                f.write(f"{int(bp)}\t{bp / 1e6 * (1.0 + 0.5 * math.sin(bp / L * math.pi)):.4f}\n")

    def smooth(x, k=15):
        return np.convolve(np.pad(x, k, mode="edge"), np.ones(2 * k + 1) / (2 * k + 1), mode="valid")

    asm_names, pools, truth_rows = [], [("SAMPLE", "ROLE", "GROUP")], []
    level_true, inf_B, inf_level = {}, {}, {}
    for t, (tax, n_asm) in enumerate(taxa):
        base = np.clip(smooth(rng.beta(2, 4, W)) + 0.08 * t, 0.05, 0.9)
        hi = rng.random(W) < 0.0
        for c0 in rng.choice(W - 40, 3, replace=False):                     # three low-contrast stretches
            hi[c0:c0 + 40] = True
        base = np.where(hi, rng.uniform(0.78, 0.9, W), base)
        keeps = []
        for a in range(n_asm):
            d = np.clip(base + rng.normal(0, 0.05, W), 0.02, 0.97)
            name = f"{tax}_asm{a + 1}"; asm_names.append(f"{name}:{tax}"); keeps.append(d)
            _write_windows(f"{out_dir}/reference/{name}.tsv.gz", chrom, start, B * d, window)
        level_true[tax] = np.clip(base + smooth(rng.normal(0, 0.12, W), 5) * 0.6, 0.02, 0.97)  # our donors differ
        q = np.prod([1 - k for k in keeps], axis=0)                          # share of B73 k-mers in no assembly
        inf_B[tax] = B * q
        inf_level[tax] = np.clip(rng.beta(2, 8, W), 0.02, 0.6)              # our donors keep a few of them
        _write_windows(f"{out_dir}/informative/sets/B73_inf_{tax}.tsv.gz", chrom, start, inf_B[tax], window)
        os.makedirs(f"{out_dir}/informative/windows/{tax}", exist_ok=True)
    with open(f"{out_dir}/assemblies.txt", "w") as f:
        f.write(",".join(asm_names) + "\n")

    def counts(Bw, lev, frac, lam):
        p = 1 - math.exp(-lam)
        share = lev * p + (1 - lev) * (1 - np.exp(-(1 - frac) * lam))
        return Bw * share * bias * np.exp(rng.normal(0, noise, len(Bw)))

    samples = []
    for i in range(n_controls):
        s = f"B73ctl{i + 1:02d}"; pools.append((s, "control", "B73")); samples.append((s, None))
    for tax, _ in taxa:
        for i in range(pools_per_taxon):
            s = f"{tax}_pool{i + 1:03d}"; pools.append((s, "donor", tax)); samples.append((s, tax))
    for s, tax in samples:
        lam = rng.uniform(0.25, 0.5)
        if tax is None:
            frac = np.zeros(W); st = np.zeros(W, np.int8)
        else:
            st = np.empty(W, np.int8); frac = np.empty(W)
            while True:                                                      # like BC2S3 pools: 3-25% introgressed
                for c in range(n_chr):
                    sl = slice(c * win_per_chr, (c + 1) * win_per_chr)
                    st[sl], frac[sl] = _states(rng, win_per_chr, switch, prior)
                if 0.03 <= np.mean(st > 0) <= 0.25:
                    break
            for c, s0, k in zip(chrom, start, st):
                truth_rows.append((s, c, s0, k))
        lev = level_true[tax] if tax else np.full(W, 0.5)
        _write_windows(f"{out_dir}/windows/{s}.tsv.gz", chrom, start, counts(B, lev, frac, lam), window)
        for t2, _ in taxa:                                                   # informative counts: controls for every taxon
            if tax is None or tax == t2:
                il = inf_level[t2]
                _write_windows(f"{out_dir}/informative/windows/{t2}/{s}.tsv.gz", chrom, start,
                               counts(inf_B[t2], il, frac, lam), window)
    with open(f"{out_dir}/pools.tsv", "w") as f:
        for row in pools:
            f.write("\t".join(row) + "\n")
    with gzip.open(f"{out_dir}/truth/states.tsv.gz", "wt") as f:
        f.write("SAMPLE\tCHROM\tSTART\tSTATE\n")
        for s, c, s0, k in truth_rows:
            f.write(f"{s}\t{c}\t{s0}\t{('B73', 'SEG', 'DONOR')[k]}\n")
    return ",".join(asm_names)
