"""Shared by the rt_*.py scripts: paths and loading of the four call sets.

Call sets (states 0 = B73, 1 = segregating / het, 2 = homozygous teosinte):
  snp   ZEAL's SNP calls, qtl/mapping_strict          (repository sawers-rellan-labs/zeal_introgression_finder)
  comb  ZEAL's combined set, qtl/mapping_combined     (same repository; takes the dose from fix1)
  fix1  k-mer calls without BC1 data, data/introgression_fix1
  bc1   k-mer calls with the BC1 term, data/introgression_bc1
The results in data/introgression_bc1/checks/rnaseq were made with ZEAL commit 8bf01a2 (30 Dec 2026).
"""
import argparse, os
import numpy as np, pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CHROMS = [f"chr{i}" for i in range(1, 11)]
STATE = {"B73": 0, "SEG": 1, "DONOR": 2}


def args(desc, **extra):
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--zeal", required=True, help="checkout of zeal_introgression_finder (commit 8bf01a2)")
    ap.add_argument("--work", required=True, help="folder for intermediate files (not for the repository)")
    ap.add_argument("--out", default=os.path.join(REPO, "data/introgression_bc1/checks/rnaseq"))
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    return a


def bed(path):
    x = pd.read_csv(path, sep="\t", comment="#", header=None, low_memory=False).iloc[:, :5]
    x.columns = ["chrom", "start", "end", "line", "state"]
    x = x[x.start.astype(str).str.isnumeric()].copy()
    for c in ("start", "end", "state"):
        x[c] = x[c].astype(int)
    return x


def tracts(path):
    t = pd.read_csv(path, sep="\t")
    return pd.DataFrame(dict(chrom=t.CHROM, start=t.START, end=t.END, line=t.SAMPLE, state=t.STATE.map(STATE)))


def load_calls(zeal):
    q = os.path.join(zeal, "qtl")
    return {"snp": bed(f"{q}/mapping_strict/zeal_mapping_strict.segments.bed.gz"),
            "comb": bed(f"{q}/mapping_combined/zeal_mapping_combined.segments.bed.gz"),
            "fix1": tracts(f"{REPO}/data/introgression_fix1/tracts_all.tsv.gz"),
            "bc1": tracts(f"{REPO}/data/introgression_bc1/tracts_all.tsv.gz")}


def line_info(zeal):
    return pd.read_csv(f"{zeal}/qtl/zeal_lines.tsv", sep="\t", low_memory=False).set_index("id")


def pool_summary():
    return pd.read_csv(f"{REPO}/data/introgression_bc1/pool_summary.tsv", sep="\t")


def load_rna(work):
    """read counts on chr1-10: positions, reads with the B73 base (ref), with the other base (alt), sample names"""
    q = np.load(f"{work}/rna_counts.npz")
    keep = np.isin(q["chrom"].astype(str), CHROMS)
    return (q["chrom"].astype(str)[keep], q["pos"][keep], q["ref"][keep].astype(int), q["alt"][keep].astype(int),
            [str(s) for s in q["samples"]])


def used_lines(out, noisy):
    """RNA samples that match the line of their plot, one per line, clean DNA pools only"""
    k = pd.read_csv(f"{out}/rna_sample_key.tsv", sep="\t")
    return k[(k.genotype_match_rank <= 5) & ~k.dna_line.isin(noisy) & ~k.dna_line.duplicated(keep=False)].reset_index(drop=True)


def to_grid(t, lines, w):
    """{(line, chrom): state per window of w bp, by the window's middle; -1 = no call}"""
    g = {}
    for (l, c), x in t[t.line.isin(lines)].groupby(["line", "chrom"], sort=False):
        v = np.full(int(x.end.max() // w) + 1, -1, np.int8)
        for a, b, s in zip(x.start.values, x.end.values, x.state.values):
            v[max(0, int(np.ceil((a - w / 2) / w))):int((b - w / 2) // w) + 1] = s
        g[l, c] = v
    return g


def teosinte_site_prob(ref, alt, state_all, all_alt_freq, donor):
    """Per site and line: how likely the line's teosinte carries the other base there.
    Learned from the OTHER lines, in regions where all call sets agree: same teosinte plant first, then same taxon,
    then all lines. state_all: agreed state per site and line, -1 where the sets differ.
    Sites whose other base also shows up in agreed B73 regions (> 2%) or in > 25% of all RNA samples get 0."""
    d = ref + alt
    b0 = (state_all == 0) & (d > 0)
    nb, xb = b0.sum(1), ((alt > 0) & b0).sum(1)
    clean = (nb >= 10) & (xb / np.maximum(nb, 1) <= .02) & (all_alt_freq <= .25)
    w = np.where(state_all == 2, 1., np.where(state_all == 1, .5, 0.)) * (d > 0) * (1 - .5 ** d)
    x = ((alt > 0) & (state_all > 0)).astype(float)
    P = np.zeros(d.shape); gx, gw = x.sum(1), w.sum(1)
    tax = np.array([z[:2] for z in donor])
    for t in np.unique(tax):
        jt = np.flatnonzero(tax == t); tx, tw = x[:, jt].sum(1), w[:, jt].sum(1)
        for j in jt:
            jd = [z for z in jt if donor[z] == donor[j] and z != j]
            pg = (gx - x[:, j] + .1) / (gw - w[:, j] + 2)
            pt = (tx - x[:, j] + 3 * pg) / (tw - w[:, j] + 3)
            P[:, j] = (x[:, jd].sum(1) + 1.5 * pt) / (w[:, jd].sum(1) + 1.5)
    P = np.clip(P, .005, .95); P[~clean] = 0
    return P
