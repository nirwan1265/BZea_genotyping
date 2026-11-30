"""Pick the switch rate rho over all pools and write the calls.

rho: summed log-likelihood over donor pools that are not NOISY (sigma > noisy_sigma) and whose taxon has a DONOR
level (an assembly); the rho with the highest total is used for every pool. Calls: the most likely state per window (forward-backward), joined into tracts.

Outputs in out_dir:
  rho_loglik.tsv    rho, total log-likelihood (relative to the best), and per taxon
  pool_summary.tsv  SAMPLE ROLE GROUP SIGMA FLAG PARAM_KIND PARAM FRAC_B73 FRAC_SEG FRAC_DONOR DONOR_SHARE N_TRACTS
  tracts_all.tsv.gz SAMPLE GROUP CHROM START END STATE
  blocks_<GROUP>.pdf one page per pool (optional, needs matplotlib)
"""
import glob
import gzip
import os

import numpy as np

from . import STATES, io
from .hmm import runs


def load_npz(f):
    with np.load(f, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def collect(hmm_dir, ref_dir, out_dir, window=100000, noisy_sigma=0.15, plots=False, rho=None, log=print):
    os.makedirs(out_dir, exist_ok=True)
    chrom, start, _ = io.read_windows(f"{ref_dir}/B73.tsv.gz")
    P = {os.path.basename(f)[:-4]: load_npz(f) for f in sorted(glob.glob(f"{hmm_dir}/*.npz"))}
    if not P:
        raise SystemExit(f"no .npz in {hmm_dir}")
    grid = P[next(iter(P))]["rho_grid"]
    info = {s: dict(role=str(z["role"]), group=str(z["taxon"]), sigma=float(z["sigma"])) for s, z in P.items()}
    for s in info:
        info[s]["flag"] = "NOISY" if info[s]["sigma"] > noisy_sigma else "ok"
    use = [s for s in P if info[s]["role"] == "donor" and info[s]["flag"] == "ok" and str(P[s]["param_kind"]) != "constant_d"]
    if not use:
        raise SystemExit("no donor pools that pass the noise cut-off")
    L = np.sum([P[s]["loglik"] for s in use], axis=0)
    j = int(np.argmax(L)) if rho is None else int(np.argmin(np.abs(grid - rho)))
    groups = sorted({info[s]["group"] for s in use})
    per = {g: np.sum([P[s]["loglik"] for s in use if info[s]["group"] == g], axis=0) for g in groups}
    with open(f"{out_dir}/rho_loglik.tsv", "w") as f:
        f.write("RHO\tALL\t" + "\t".join(groups) + "\n")
        for k, r in enumerate(grid):
            f.write(f"{r:g}\t{L[k] - L.max():.1f}\t" + "\t".join(f"{per[g][k] - per[g].max():.1f}" for g in groups) + "\n")
    log(f"rho from {len(use)} donor pools (not NOISY): {'best' if rho is None else 'chosen'} rho = {grid[j]:g}")
    blocks = {}
    with open(f"{out_dir}/pool_summary.tsv", "w") as summ, gzip.open(f"{out_dir}/tracts_all.tsv.gz", "wt") as tr:
        summ.write("SAMPLE\tROLE\tGROUP\tSIGMA\tFLAG\tPARAM_KIND\tPARAM\tFRAC_B73\tFRAC_SEG\tFRAC_DONOR\tDONOR_SHARE\tN_TRACTS\n")
        tr.write("SAMPLE\tGROUP\tCHROM\tSTART\tEND\tSTATE\n")
        for s, z in P.items():
            st = z["states_R1"][j]; v = st[st >= 0]
            fB, fS, fD = (np.mean(v == k) for k in range(3))
            bl = runs(st, chrom, start, window); blocks[s] = bl
            nt = sum(1 for b in bl if b[3] > 0)
            i = info[s]
            summ.write(f"{s}\t{i['role']}\t{i['group']}\t{i['sigma']:.3f}\t{i['flag']}\t{z['param_kind']}\t"
                       f"{z['par_best'][j]:g}\t{fB:.4f}\t{fS:.4f}\t{fD:.4f}\t{fD + fS / 2:.4f}\t{nt}\n")
            for c, b0, b1, k in bl:
                tr.write(f"{s}\t{i['group']}\t{c}\t{b0}\t{b1}\t{STATES[k]}\n")
    log(f"wrote {out_dir}/rho_loglik.tsv, pool_summary.tsv, tracts_all.tsv.gz")
    if plots:
        _plots(P, info, blocks, chrom, start, window, j, out_dir, log)
    return float(grid[j])


def _plots(P, info, blocks, chrom, start, window, j, out_dir, log):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        from matplotlib.patches import Patch
    except ImportError:
        log("matplotlib not installed: no figures (pip install 'kintro[plots]')"); return
    col = {0: "#3A6FB5", 1: "#DDAA33", 2: "#BB5566"}
    chs = list(dict.fromkeys(chrom)); clen = {c: start[chrom == c].max() + window for c in chs}
    leg = [Patch(color=col[0], label="B73: all plants AA"), Patch(color=col[1], label="SEG: plants AA, AB or BB"),
           Patch(color=col[2], label="DONOR: all plants BB")]
    for g in sorted({i["group"] for i in info.values()}):
        with PdfPages(f"{out_dir}/blocks_{g}.pdf") as pdf:
            for s in sorted(x for x in P if info[x]["group"] == g):
                fig, ax = plt.subplots(figsize=(11, 6.5))
                for n, c in enumerate(chs):
                    y = len(chs) - 1 - n
                    ax.add_patch(plt.Rectangle((0, y - 0.35), clen[c] / 1e6, 0.7, color=col[0], lw=0))
                    for cc, b0, b1, k in blocks[s]:
                        if cc == c and k > 0:
                            ax.add_patch(plt.Rectangle((b0 / 1e6, y - 0.35), (b1 - b0) / 1e6, 0.7, color=col[k], lw=0))
                st = P[s]["states_R1"][j]; v = st[st >= 0]
                ax.set_title(f"{s} ({g}), donor share {100 * (np.mean(v == 2) + np.mean(v == 1) / 2):.1f}%"
                             + ("  [NOISY]" if info[s]["flag"] == "NOISY" else ""), fontweight="bold")
                ax.set_yticks(range(len(chs))); ax.set_yticklabels(chs[::-1])
                ax.set_xlim(0, max(clen.values()) / 1e6 + 5); ax.set_ylim(-0.8, len(chs) - 0.2)
                ax.set_xlabel("Position (Mb)"); ax.tick_params(axis="y", length=0)
                for sp in ("top", "right", "left"):
                    ax.spines[sp].set_visible(False)
                ax.legend(handles=leg, loc="lower right", fontsize=9); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
    log(f"wrote {out_dir}/blocks_<GROUP>.pdf")
