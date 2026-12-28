#!/usr/bin/env python
"""
bc1 / 3 — score the pilot pools: how many teosinte-allele k-mers of each BC1 site set does each pool carry,
per 100 kb window and per our call (B73 / SEG / DONOR).

Site filters: an alt k-mer is kept if it is not in B73 v5 (ALT, bc1_2_prep) and not seen in any of the 10
B73 control pools. A site's ref k-mer counts only if it is single-copy in B73 (REFU).

Outputs in <out>:
  bc1_pilot_windows.tsv.gz  one row per pool, site set and 100 kb window: donor pools with their own
                            teosinte plant's set, controls with every set. Columns: SAMPLE ROLE plant_set
                            chrom win state n_sites alt_found ref_sites ref_found n_f1 alt_found_f1
                            (n_f1 / alt_found_f1: the sites where the pool's own F1 plant's BC1 pool had alt reads;
                            state: our call at the window's middle, from tracts_all; '-' for controls)
  bc1_by_state.tsv          per pool and our call: sites, alt k-mers found, ref k-mers found, alt share
  bc1_donor_test.tsv        per donor pool and site set: alt k-mers found per site inside our teosinte tracts,
                            and the rank of the pool's own teosinte plant among the 6 sets (1 = right plant)
  bc1_3_summary.txt         the headline numbers

Full run (--plant P, one array task per teosinte plant): only P's donor pools, P's k-mers (sets/P.ALT.txt.gz,
sets/P.REFU.txt.gz); the controls only to drop alt k-mers they carry. No donor-plant test (one set per pool).
Per-plant outputs: windows/P.tsv.gz, hmm_windows/P.tsv.gz, by_state/P.tsv, summary/P.txt.
--merge then joins by_state/ and summary/ into bc1_by_state.tsv and bc1_3_summary.txt.

Run (python env with numpy and pandas):
  cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1 && bash bc1_submit.sh windows        # pilot
  cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1 && bash bc1_submit.sh windows full   # all plants
"""
import argparse, gzip, os
import numpy as np
import pandas as pd


def read_set(path):
    with gzip.open(path, "rt") as f:
        return set(line.split("\t")[0].strip() for line in f if line.strip())


def read_counts(path):
    with gzip.open(path, "rt") as f:
        return set(line.split("\t")[0] for line in f if line.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bc1_dir", required=True)
    ap.add_argument("--tracts", required=True, help="tracts_all.tsv.gz of our calls (SAMPLE GROUP CHROM START END STATE)")
    ap.add_argument("--plants", required=True)
    ap.add_argument("--window", type=int, default=100000)
    ap.add_argument("--hmm_windows", default="", help="step 19 B73.tsv.gz: also count each donor pool's sites on the HMM's own windows")
    ap.add_argument("--pools_name", default="pilot_pools.tsv")
    ap.add_argument("--plant", default="", help="full run: this teosinte plant only (per-plant outputs)")
    ap.add_argument("--merge", action="store_true", help="full run: join the per-plant tables and summaries")
    a = ap.parse_args()
    if a.merge:
        return merge(a.bc1_dir)
    one = bool(a.plant)
    hchrom = hstart = None
    if a.hmm_windows:
        hw_ = pd.read_csv(a.hmm_windows, sep="\t", usecols=["seqname", "start"])
        hchrom, hstart = hw_["seqname"].values.astype(str), hw_["start"].values.astype(np.int64)
    plants = [a.plant] if one else a.plants.split(",")
    D = a.bc1_dir
    pools = pd.read_csv(os.path.join(D, a.pools_name), sep="\t", dtype=str)
    if one:
        pools = pools[(pools["ROLE"] == "control") | (pools["teosinte_plant"] == a.plant)].reset_index(drop=True)
        for sub in ("windows", "hmm_windows", "by_state", "summary"):
            os.makedirs(os.path.join(D, sub), exist_ok=True)
    out = (dict(win=os.path.join(D, "windows", f"{a.plant}.tsv.gz"), hmm=os.path.join(D, "hmm_windows", f"{a.plant}.tsv.gz"),
                state=os.path.join(D, "by_state", f"{a.plant}.tsv"), summ=os.path.join(D, "summary", f"{a.plant}.txt"))
           if one else dict(win=os.path.join(D, "bc1_pilot_windows.tsv.gz"), hmm=os.path.join(D, "bc1_hmm_windows.tsv.gz"),
                            state=os.path.join(D, "bc1_by_state.tsv"), summ=os.path.join(D, "bc1_3_summary.txt")))
    have = {s for s in pools["SAMPLE"] if os.path.exists(os.path.join(D, "counts", f"{s}.txt.gz"))}
    miss = sorted(set(pools["SAMPLE"]) - have)
    print(f"pools with counts: {len(have)} of {len(pools)}" + (f"; missing: {', '.join(miss[:10])}" if miss else ""))
    if miss:   # never score windows from missing counts: they would read as "no teosinte k-mers"
        raise SystemExit(f"ERROR: {len(miss)} pools have no counts in {D}/counts (bc1_2 failed or not run): {', '.join(miss[:10])}")
    pools = pools[pools["SAMPLE"].isin(have)].reset_index(drop=True)
    ctrl = pools.loc[pools["ROLE"] == "control", "SAMPLE"].tolist()

    pre = f"{a.plant}." if one else ""
    alt_keep = read_set(os.path.join(D, "sets", f"{pre}ALT.txt.gz"))
    refu = read_set(os.path.join(D, "sets", f"{pre}REFU.txt.gz"))
    found = {s: read_counts(os.path.join(D, "counts", f"{s}.txt.gz")) for s in pools["SAMPLE"]}
    in_ctrl = set().union(*[found[s] for s in ctrl]) if ctrl else set()
    log = []

    sites = {}
    for p in plants:
        d = pd.read_csv(os.path.join(D, "sites", f"{p}.sites.tsv.gz"), sep="\t", dtype={"pos": np.int64})
        n0 = len(d)
        d = d[d["alt_kmer"].isin(alt_keep)]
        n1 = len(d)
        d = d[~d["alt_kmer"].isin(in_ctrl)].reset_index(drop=True)
        d["ref_ok"] = d["ref_kmer"].isin(refu)
        d["win"] = (d["pos"] // a.window) * a.window
        if hchrom is not None:                                                   # HMM window = last window start <= pos
            hwi = np.full(len(d), -1)
            for c in np.unique(d["chrom"].values):
                gi = np.where(hchrom == c)[0]
                if not len(gi):
                    continue
                o = np.argsort(hstart[gi]); gi = gi[o]
                m = (d["chrom"].values == c)
                j = np.searchsorted(hstart[gi], d["pos"].values[m] - 1, side="right") - 1   # starts 0-based, pos 1-based
                hwi[m] = np.where(j >= 0, gi[np.clip(j, 0, len(gi) - 1)], -1)
            d["hw"] = hwi
        sites[p] = d
        log.append(f"{p}: {n0} sites; {n0 - n1} alt k-mers in B73 v5; {n1 - len(d)} seen in B73 controls; "
                   f"{len(d)} kept ({d['ref_ok'].sum()} with a single-copy B73 k-mer)")
        print(log[-1], flush=True)

    tr = pd.read_csv(a.tracts, sep="\t", dtype={"START": np.int64, "END": np.int64})
    tr = tr[tr["SAMPLE"].isin(set(pools["SAMPLE"]))]
    trg = {k: g.sort_values("START") for k, g in tr.groupby(["SAMPLE", "CHROM"])}

    def state_at(sample, chrom, pos):
        g = trg.get((sample, chrom))
        out = np.full(len(pos), "-", dtype=object)
        if g is None:
            return out
        i = np.searchsorted(g["START"].values, pos, side="right") - 1
        ok = (i >= 0)
        ii = np.clip(i, 0, len(g) - 1)
        ok &= pos < g["END"].values[ii]
        out[ok] = g["STATE"].values[ii][ok]
        return out

    def site_states(sample, d):
        st = np.empty(len(d), dtype=object)
        for c, g in d.groupby("chrom", sort=False):
            st[g.index.values] = state_at(sample, c, g["pos"].values)
        return st

    win_rows, state_rows, test_rows, hmm_rows = [], [], [], []
    for _, r in pools.iterrows():
        S, role = r["SAMPLE"], r["ROLE"]
        fs = found[S]
        if one and role == "control":                                       # full run: controls only filter
            continue
        sets_here = plants if role == "control" else [r["teosinte_plant"]]
        # donor-plant test: every set, sites inside our teosinte tracts
        if role == "donor" and len(plants) > 1:
            for p in plants:
                d = sites[p]
                st = site_states(S, d)
                teo = np.isin(st, ["SEG", "DONOR"])
                hit = d["alt_kmer"].isin(fs).values
                test_rows.append(dict(SAMPLE=S, own_plant=r["teosinte_plant"], plant_set=p,
                                      teo_sites=int(teo.sum()), alt_found_teo=int((hit & teo).sum()),
                                      b73_sites=int((st == "B73").sum()), alt_found_b73=int((hit & (st == "B73")).sum())))
        for p in sets_here:
            d = sites[p]
            st = site_states(S, d)
            hit = d["alt_kmer"].isin(fs).values
            rhit = (d["ref_kmer"].isin(fs) & d["ref_ok"]).values
            f1 = d["alt_pools"].astype(str).str.split(",").apply(lambda x: r["bc1_sample"] in x).values \
                if role == "donor" else np.zeros(len(d), bool)
            t = pd.DataFrame(dict(chrom=d["chrom"].values, win=d["win"].values, n_sites=1, alt_found=hit.astype(int),
                                  ref_sites=d["ref_ok"].values.astype(int), ref_found=rhit.astype(int),
                                  n_f1=f1.astype(int), alt_found_f1=(hit & f1).astype(int), state=st))
            w = t.groupby(["chrom", "win"], sort=False).agg(
                n_sites=("n_sites", "sum"), alt_found=("alt_found", "sum"), ref_sites=("ref_sites", "sum"),
                ref_found=("ref_found", "sum"), n_f1=("n_f1", "sum"), alt_found_f1=("alt_found_f1", "sum"),
                state=("state", lambda x: x.iloc[len(x) // 2])).reset_index()
            w.insert(0, "plant_set", p); w.insert(0, "ROLE", role); w.insert(0, "SAMPLE", S)
            if role == "control":
                w["state"] = "-"
            win_rows.append(w)
            if role == "donor" and "hw" in d.columns:                           # the HMM's own windows (exact)
                k = d["hw"].values >= 0
                hw = pd.DataFrame(dict(hw=d["hw"].values[k], n_sites=1, alt_found=hit[k].astype(int))).groupby("hw").sum()
                hmm_rows.append(pd.DataFrame(dict(SAMPLE=S, chrom=hchrom[hw.index], start=hstart[hw.index],
                                                  n_sites=hw["n_sites"].values, alt_found=hw["alt_found"].values)))
            g = t.assign(state=("control" if role == "control" else t["state"])).groupby("state").agg(
                sites=("n_sites", "sum"), alt_found=("alt_found", "sum"), ref_sites=("ref_sites", "sum"),
                ref_found=("ref_found", "sum"), n_f1=("n_f1", "sum"), alt_found_f1=("alt_found_f1", "sum")).reset_index()
            g.insert(0, "plant_set", p); g.insert(0, "ROLE", role); g.insert(0, "SAMPLE", S)
            state_rows.append(g)
        print(f"{S}: done", flush=True)

    W = pd.concat(win_rows, ignore_index=True)
    W.to_csv(out["win"], sep="\t", index=False, compression="gzip")
    if hmm_rows:
        pd.concat(hmm_rows, ignore_index=True).to_csv(out["hmm"], sep="\t", index=False, compression="gzip")
        print(f"WROTE: {out['hmm']} (donor pools, own plant's sites, on the HMM's windows)")
    B = pd.concat(state_rows, ignore_index=True)
    B["alt_per_site"] = B["alt_found"] / B["sites"].clip(lower=1)
    B["ref_per_site"] = B["ref_found"] / B["ref_sites"].clip(lower=1)
    B.to_csv(out["state"], sep="\t", index=False)
    T = pd.DataFrame(test_rows)
    if len(T):
        T["alt_per_teo_site"] = T["alt_found_teo"] / T["teo_sites"].clip(lower=1)
        T["rank"] = T.groupby("SAMPLE")["alt_per_teo_site"].rank(ascending=False, method="min")
        T.to_csv(os.path.join(D, "bc1_donor_test.tsv"), sep="\t", index=False)
    # headline: alt k-mers found per site, pooled over pools, by our call
    tot = B.groupby("state")[["sites", "alt_found", "ref_sites", "ref_found"]].sum()
    tot["alt_per_site"] = tot["alt_found"] / tot["sites"]
    tot["ref_per_site"] = tot["ref_found"] / tot["ref_sites"].clip(lower=1)
    log.append("\nalt k-mers found per site, all pools here, by our call" + ("" if one else " (controls: every set)")
               + ":\n" + tot.to_string())
    if len(T):
        own = T[T["plant_set"] == T["own_plant"]]
        ok = own[own["teo_sites"] >= 100]
        log.append(f"\ndonor-plant test (pools with >= 100 sites in our teosinte tracts): own plant ranks first in "
                   f"{(ok['rank'] == 1).sum()} of {len(ok)} pools")
    txt = "\n".join(log)
    print(txt)
    open(out["summ"], "w").write(txt + "\n")
    print(f"WROTE: {out['win']}, {out['state']}, {out['summ']}" + ("" if one else ", bc1_donor_test.tsv"))


def merge(D):
    """full run: join per-plant by_state tables and summaries"""
    import glob
    fs = sorted(glob.glob(os.path.join(D, "by_state", "*.tsv")))
    if not fs:
        raise SystemExit(f"no {D}/by_state/*.tsv (bc1_3 per plant)")
    B = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
    B.to_csv(os.path.join(D, "bc1_by_state.tsv"), sep="\t", index=False)
    tot = B.groupby("state")[["sites", "alt_found", "ref_sites", "ref_found"]].sum()
    tot["alt_per_site"] = tot["alt_found"] / tot["sites"]
    tot["ref_per_site"] = tot["ref_found"] / tot["ref_sites"].clip(lower=1)
    pools = pd.read_csv(os.path.join(D, "pools.tsv"), sep="\t", dtype=str)
    nd = (pools["ROLE"] == "donor").sum(); nb = B.loc[B["ROLE"] == "donor", "SAMPLE"].nunique()
    head = [f"plants: {len(fs)}; donor pools scored: {nb} of {nd}",
            "\nalt k-mers found per site, all donor pools, by our call:\n" + tot.to_string(), "\nper plant:"]
    lines = []
    for f in sorted(glob.glob(os.path.join(D, "summary", "*.txt"))):
        lines.append(open(f).read().split("\n")[0])
    txt = "\n".join(head + lines)
    print(txt)
    open(os.path.join(D, "bc1_3_summary.txt"), "w").write(txt + "\n")
    print(f"WROTE: {D}/bc1_by_state.tsv, {D}/bc1_3_summary.txt")


if __name__ == "__main__":
    main()
