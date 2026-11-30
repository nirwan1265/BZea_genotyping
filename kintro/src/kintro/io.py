"""Reading inputs: window k-mer counts, pool tables and genetic maps."""
import gzip
from bisect import bisect_right

import numpy as np


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_windows(path):
    """Window table (KCFtools-style): tab-separated with columns seqname, start, observed_kmers.
    Returns (chrom, start, observed) as numpy arrays."""
    chrom, start, obs = [], [], []
    with _open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        ic, istart, iobs = head.index("seqname"), head.index("start"), head.index("observed_kmers")
        for line in f:
            p = line.rstrip("\n").split("\t")
            chrom.append(p[ic]); start.append(int(p[istart])); obs.append(float(p[iobs]))
    return np.array(chrom), np.array(start), np.array(obs)


def read_pools(path):
    """Pool table: tab-separated, header line, columns SAMPLE, ROLE (donor / control), GROUP (donor taxon).
    Returns two dicts: role[sample], group[sample]."""
    role, group = {}, {}
    with _open(path) as f:
        next(f)
        for line in f:
            p = line.rstrip("\r\n").split("\t")
            if len(p) >= 3 and p[0]:
                role[p[0]], group[p[0]] = p[1], p[2]
    return role, group


def read_map(path):
    """Genetic map of one chromosome: whitespace-separated lines, first column bp, last column cM
    (lines starting with '#' or 'locus' are skipped)."""
    bp, cm = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("locus"):
                continue
            p = line.split()
            if len(p) < 2:
                continue
            try:
                b, c = int(float(p[0])), float(p[-1])
            except ValueError:
                continue
            bp.append(b); cm.append(c)
    if len(bp) < 2:
        raise RuntimeError(f"map too small: {path}")
    z = sorted(zip(bp, cm))
    return [x for x, _ in z], [y for _, y in z]


def interp_cm(bp_map, cm_map, pos):
    """Linear interpolation (and extrapolation at the ends) of the genetic position of a bp position."""
    i = bisect_right(bp_map, pos) - 1
    if i < 0:
        x0, x1, y0, y1 = bp_map[0], bp_map[1], cm_map[0], cm_map[1]
        return y0 if x1 == x0 else y0 + (pos - x0) * (y1 - y0) / (x1 - x0)
    if i >= len(bp_map) - 1:
        x0, x1, y0, y1 = bp_map[-2], bp_map[-1], cm_map[-2], cm_map[-1]
        return y1 if x1 == x0 else y0 + (pos - x0) * (y1 - y0) / (x1 - x0)
    x0, x1, y0, y1 = bp_map[i], bp_map[i + 1], cm_map[i], cm_map[i + 1]
    return y0 if x1 == x0 else y0 + (pos - x0) * (y1 - y0) / (x1 - x0)
