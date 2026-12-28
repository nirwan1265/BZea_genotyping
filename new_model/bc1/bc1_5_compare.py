#!/usr/bin/env python
"""
bc1 / 5 — compare the pilot calls with the BC1 term (bc1_4) against the with_levels calls, same pools, same rho.

Outputs in <bc1_dir>:
  bc1_hmm_compare.tsv       per pool: Mb in each old -> new call (B73/SEG/DONOR), and the pool's BC1 parameters
  bc1_hmm_changes.tsv.gz    every window whose call changed: SAMPLE chrom start old new alt_found n_sites
  bc1_hmm_rho.tsv           total log-likelihood of the pilot pools per rho (to see whether rho should move)
  bc1_5_summary.txt         the headline numbers

Run (python env with numpy and pandas): submitted by bash bc1_submit.sh hmm (after bc1_4)
"""
import argparse, gzip, os
import numpy as np
import pandas as pd

NAMES = np.array(["B73", "SEG", "DONOR"])


def windows(path):
    c, s = [], []
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); ic, ist = h.index("seqname"), h.index("start")
        for line in f:
            p = line.rstrip("\n").split("\t"); c.append(p[ic]); s.append(int(p[ist]))
    return np.array(c), np.array(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bc1_dir", required=True)
    ap.add_argument("--old_dir", required=True)
    ap.add_argument("--ref_b73", required=True, help="step 19 B73.tsv.gz (the windows)")
    ap.add_argument("--rho", type=float, default=1.5)
    ap.add_argument("--new_dir", required=True, help="bc1_4 output (BC1_HMM_DIR)")
    ap.add_argument("--pools_name", default="pilot_pools.tsv")
    a = ap.parse_args()
    D = a.bc1_dir
    chrom, start = windows(a.ref_b73)
    pools = pd.read_csv(os.path.join(D, a.pools_name), sep="\t", dtype=str)
    pools = pools[pools["ROLE"] == "donor"]
    import glob
    bwf = [os.path.join(D, "bc1_hmm_windows.tsv.gz")]
    if not os.path.exists(bwf[0]):                                          # full run: one file per teosinte plant
        bwf = sorted(glob.glob(os.path.join(D, "hmm_windows", "*.tsv.gz")))
    bw = pd.concat([pd.read_csv(f, sep="\t", usecols=["SAMPLE", "chrom", "start", "n_sites", "alt_found"]) for f in bwf],
                   ignore_index=True)
    bwg = {k: g for k, g in bw.groupby("SAMPLE")}
    empty = bw.iloc[:0]
    pos = {(c, int(s)): i for i, (c, s) in enumerate(zip(chrom, start))}

    rows, changes, rho_old, rho_new = [], [], None, None
    for S in pools["SAMPLE"]:
        fo, fn = f"{a.old_dir}/{S}.npz", f"{a.new_dir}/{S}.npz"
        if not (os.path.exists(fo) and os.path.exists(fn)):
            continue
        with np.load(fo, allow_pickle=True) as zo, np.load(fn, allow_pickle=True) as zn:
            grid = zo["rho_grid"]; j = int(np.argmin(np.abs(grid - a.rho)))
            so, sn = zo["states_R1"][j].astype(int), zn["states_R1"][j].astype(int)
            lo, ln = zo["loglik"].astype(float), zn["loglik"].astype(float)
            par = zn["bc1"] if "bc1" in zn.files else np.full(5, np.nan)
        rho_old = lo if rho_old is None else rho_old + lo
        rho_new = ln if rho_new is None else rho_new + ln
        x = np.zeros(len(chrom)); n = np.zeros(len(chrom))
        g = bwg.get(S, empty)
        ii = np.array([pos.get((c, int(s_)), -1) for c, s_ in zip(g["chrom"], g["start"])])
        k = ii >= 0; x[ii[k]] = g["alt_found"].values[k]; n[ii[k]] = g["n_sites"].values[k]
        both = (so >= 0) & (sn >= 0)
        r = dict(SAMPLE=S, teosinte_plant=pools.loc[pools["SAMPLE"] == S, "teosinte_plant"].iloc[0],
                 bc1_background=par[0], bc1_full=par[1], bc1_haplotype_share=par[2], bc1_overdispersion=par[3])
        for i in range(3):
            for jj in range(3):
                r[f"{NAMES[i]}_to_{NAMES[jj]}_Mb"] = np.sum(both & (so == i) & (sn == jj)) / 10
        rows.append(r)
        ch = np.where(both & (so != sn))[0]
        if len(ch):
            changes.append(pd.DataFrame(dict(SAMPLE=S, chrom=chrom[ch], start=start[ch], old=NAMES[so[ch]], new=NAMES[sn[ch]],
                                             alt_found=x[ch].astype(int), n_sites=n[ch].astype(int))))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(D, "bc1_hmm_compare.tsv"), sep="\t", index=False)
    C = pd.concat(changes, ignore_index=True) if changes else pd.DataFrame(
        columns=["SAMPLE", "chrom", "start", "old", "new", "alt_found", "n_sites"])
    C.to_csv(os.path.join(D, "bc1_hmm_changes.tsv.gz"), sep="\t", index=False, compression="gzip")
    pd.DataFrame(dict(rho=grid, loglik_old=rho_old - rho_old.max(), loglik_new=rho_new - rho_new.max())).to_csv(
        os.path.join(D, "bc1_hmm_rho.tsv"), sep="\t", index=False)

    out = [f"pools compared: {len(R)} (rho {a.rho})"]
    mb = R[[c for c in R.columns if c.endswith("_Mb")]].sum()
    out.append("Mb of calls, old -> new (all pools compared):")
    for i in NAMES:
        out.append("  " + "  ".join(f"{i}->{jj} {mb[f'{i}_to_{jj}_Mb']:9.1f}" for jj in NAMES))
    for (o, nw), g in C.groupby(["old", "new"]):
        out.append(f"changed {o}->{nw}: {len(g)} windows, teosinte k-mers found {g.alt_found.sum() / max(g.n_sites.sum(), 1):.4f} of sites")
    out.append(f"per pool, Mb B73->SEG: median {R['B73_to_SEG_Mb'].median():.1f}, max {R['B73_to_SEG_Mb'].max():.1f}; "
               f"SEG->B73: median {R['SEG_to_B73_Mb'].median():.1f}, max {R['SEG_to_B73_Mb'].max():.1f}")
    out.append("BC1 parameters, median over pools: background {:.4f}, full rate {:.3f}, haplotype share {:.2f}, overdispersion {:.4f}".format(
        *R[["bc1_background", "bc1_full", "bc1_haplotype_share", "bc1_overdispersion"]].median()))
    out.append(f"best rho over these pools: old {grid[int(np.argmax(rho_old))]}, new {grid[int(np.argmax(rho_new))]}")
    txt = "\n".join(out); print(txt)
    open(os.path.join(D, "bc1_5_summary.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
