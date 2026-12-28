#!/usr/bin/env python
"""
bc1 / 1 — donor-allele k-mer sets from the BC1 SNP sites, one per pilot teosinte plant.

For each SNP site of a teosinte plant (tier BC1_TIER, no flags, no other site within BC1_FLANK bp):
  alt 31-mer = B73 v5 sequence around the site with the teosinte (alt) base in the middle
  ref 31-mer = the same with the B73 base (a depth check: B73 alleles at the same place)
and which of the plant's BC1 pools (one per F1 plant) had alt reads there.

Before anything else it checks two assumptions on the data and stops if either fails:
  - the ref base of the sites matches B73 v5 at that position (>= 98% of SNP sites)
  - pool_counts 'S_1H_10:3/11' is alt/total per pool: the pools' sums give the columns a and n (>= 95% of sites)

Outputs in <out>:
  sites/<plant>.sites.tsv.gz  chrom pos alt_kmer ref_kmer (canonical) alt_pools (BC1 pools with alt reads)
  sets/<plant>.alt.fa, sets/<plant>.ref.fa  the k-mers, for KMC (bc1_2)
  pilot_pools.tsv             pools to count in bc1_2: the 10 B73 controls, then our donor pools whose
                              BC1 teosinte plant is a pilot plant and whose BC1 pool label is OK
  bc1_1_summary.tsv           sites kept at each filter, per plant

Full run (all teosinte plants): --list_only writes pools.tsv (controls + every usable donor pool) and
plants.txt (their teosinte plants that have BC1 site files), then one array task per plant runs with
--plants <plant> --no_pools (k-mers only; per-plant filter counts in sets/<plant>.summary.tsv).

Run (python env with numpy and pandas; a few minutes per plant):
  cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1 && bash bc1_submit.sh sets          # pilot
  cd /share/maize/ntanduk/BZea_genotyping/new_model/bc1 && bash bc1_submit.sh sets full     # all plants
"""
import argparse, gzip, os, sys
import pandas as pd

COMP = str.maketrans("ACGTN", "TGCAN")


def canon(k):
    r = k.translate(COMP)[::-1]
    return k if k <= r else r


def read_fai(path):
    fai = {}
    with open(path + ".fai") as f:
        for line in f:
            name, length, offset, lb, lw = line.split("\t")[:5]
            fai[name] = (int(length), int(offset), int(lb), int(lw))
    return fai


def fetch_chrom(fasta, fai, name):
    length, offset, lb, lw = fai[name]
    nlines = (length + lb - 1) // lb
    with open(fasta, "rb") as f:
        f.seek(offset)
        raw = f.read(nlines * lw)
    seq = raw.replace(b"\n", b"").replace(b"\r", b"")[:length]
    return seq.decode().upper()


def ref_name(chrom, fai):
    c = str(chrom)
    for cand in (c, "chr" + c, c.replace("chr", "")):
        if cand in fai:
            return cand
    return None


def read_sites(path):
    with gzip.open(path, "rt") as f:
        first = f.readline().rstrip("\n").split("\t")
    cols = ["chrom", "pos", "ref", "alt", "n", "a", "n_pools_alt", "eps", "LLR", "tier", "flags", "pool_counts"]
    header = 0 if first[0].lower() in ("chrom", "#chrom", "chr") else None
    d = pd.read_csv(path, sep="\t", header=header, dtype=str, keep_default_na=False)
    if header is None:
        d.columns = cols[:d.shape[1]]
    d.columns = [c.lstrip("#") for c in d.columns]
    d["pos"] = d["pos"].astype(int)
    return d


def parse_pools(s):
    out = {}
    if not s or s == ".":
        return out
    for item in s.split(";"):
        if ":" not in item:
            continue
        p, ct = item.split(":", 1)
        a, n = ct.split("/")
        out[p] = (int(a), int(n))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--disc", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--pools", required=True, help="D11 pools.tsv (SAMPLE, ROLE, GROUP, ...)")
    ap.add_argument("--ref", required=True, help="B73 v5 fasta with .fai")
    ap.add_argument("--plants", required=True, help="comma-separated teosinte plants, or 'all' (with --list_only)")
    ap.add_argument("--list_only", action="store_true", help="full run: write the pools table and plants.txt, then stop")
    ap.add_argument("--no_pools", action="store_true", help="full run, one plant per task: k-mers only")
    ap.add_argument("--pools_name", default="pilot_pools.tsv", help="pools table written in --out")
    ap.add_argument("--skip_groups", default="", help="space-separated taxa (GROUP) left out: the HMM does not run them")
    ap.add_argument("--tier", default="A")
    ap.add_argument("--flank", type=int, default=15)
    ap.add_argument("--ok_labels", default="no problem found;check")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    plants = a.plants.split(",")
    ok_labels = set(a.ok_labels.split(";"))
    os.makedirs(os.path.join(a.out, "sites"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "sets"), exist_ok=True)
    if not a.no_pools:
        plants = write_pools(a, plants, ok_labels)
    if a.list_only:
        return
    run_sets(a, plants)


def disc_path(disc, p, c):
    for path in (os.path.join(disc, f"{p}.chr{c}.sites.tsv.gz"), os.path.join(disc, f"{p}.{c}.sites.tsv.gz")):
        if os.path.exists(path):
            return path
    return None


def write_pools(a, plants, ok_labels):
    """pools to count: controls, then donor pools of these plants (or all) with an OK BC1 label"""
    t = pd.read_csv(a.table, dtype=str, keep_default_na=False)
    e = t.assign(SAMPLE=t["bc2s3_lines"].str.split(",")).explode("SAMPLE")
    e = e[e["SAMPLE"].str.len() > 0]
    pools = pd.read_csv(a.pools, sep="\t", dtype=str)
    pools = pools.rename(columns={pools.columns[0]: "SAMPLE", pools.columns[1]: "ROLE", pools.columns[2]: "GROUP"})
    ctrl = pools.loc[pools["ROLE"] == "control", ["SAMPLE"]].assign(ROLE="control", teosinte_plant="-",
                                                                    bc1_sample="-", bc1_family="-", label_check="-")
    skip = set(a.skip_groups.split())
    dall = pools.loc[pools["ROLE"] == "donor", ["SAMPLE", "GROUP"]]
    n_skip = int(dall["GROUP"].isin(skip).sum())
    dall = dall[~dall["GROUP"].isin(skip)]
    don = dall[["SAMPLE"]].merge(e[["SAMPLE", "teosinte_plant", "bc1_sample", "bc1_family", "label_check"]], on="SAMPLE")
    n_nobc1 = len(dall) - don["SAMPLE"].nunique()
    if plants == ["all"]:
        cand = sorted(don["teosinte_plant"].unique())
        nofile = [p for p in cand if disc_path(a.disc, p, 1) is None]
        plants = [p for p in cand if p not in nofile]
        if nofile:
            print(f"{len(nofile)} teosinte plants have no BC1 site files in {a.disc}; their lines are left out: {', '.join(nofile)}")
    n_all = len(don[don["teosinte_plant"].isin(plants)])
    don = don[don["teosinte_plant"].isin(plants) & don["label_check"].isin(ok_labels)].assign(ROLE="donor")
    pp = pd.concat([ctrl, don[ctrl.columns]], ignore_index=True)
    pp.to_csv(os.path.join(a.out, a.pools_name), sep="\t", index=False)
    plants = [p for p in plants if p in set(don["teosinte_plant"])]
    with open(os.path.join(a.out, "plants.txt"), "w") as f:
        f.write("".join(p + "\n" for p in plants))
    print(f"pools: {len(ctrl)} B73 controls + {len(don)} donor pools of {len(plants)} teosinte plants "
          f"({n_all - len(don)} left out for their BC1 label; {n_nobc1} donor pools have no BC1 pool; "
          f"{n_skip} in skipped taxa {' '.join(sorted(skip)) or '-'})")
    print(don.groupby("teosinte_plant").size().describe().to_string() if len(plants) > 10
          else don.groupby("teosinte_plant").size().to_string())
    print(f"WROTE: {a.out}/{a.pools_name}, {a.out}/plants.txt")
    return plants


def run_sets(a, plants):
    fai = read_fai(a.ref)
    summ = []
    checked = False
    handles = {}
    for p in plants:
        handles[p] = dict(
            sites=gzip.open(os.path.join(a.out, "sites", f"{p}.sites.tsv.gz.tmp"), "wt"),
            alt=open(os.path.join(a.out, "sets", f"{p}.alt.fa.tmp"), "w"),
            ref=open(os.path.join(a.out, "sets", f"{p}.ref.fa.tmp"), "w"))
        handles[p]["sites"].write("chrom\tpos\talt_kmer\tref_kmer\talt_pools\n")
        summ.append(dict(plant=p, sites=0, snp=0, tier=0, noflag=0, isolated=0, ref_ok=0, kmers=0, dup_alt=0))
    seen_alt = {p: set() for p in plants}
    k_half = a.flank

    for c in range(1, 11):
        chrom = f"chr{c}"
        rn = ref_name(chrom, fai)
        if rn is None:
            sys.exit(f"ERROR: {chrom} not in {a.ref}.fai")
        seq = fetch_chrom(a.ref, fai, rn)
        for i, p in enumerate(plants):
            path = disc_path(a.disc, p, c)
            if path is None:
                sys.exit(f"ERROR: missing {a.disc}/{p}.{chrom}.sites.tsv.gz")
            d = read_sites(path)
            s = summ[i]
            s["sites"] += len(d)
            d = d.sort_values("pos").reset_index(drop=True)
            # distance to the nearest other site (any tier), before filtering
            gap_prev = d["pos"].diff().fillna(1e9)
            gap_next = (-d["pos"].diff(-1)).fillna(1e9)
            d["isolated"] = (gap_prev > k_half) & (gap_next > k_half)
            snp = (d["ref"].str.len() == 1) & (d["alt"].str.len() == 1) & d["alt"].isin(list("ACGT"))
            s["snp"] += int(snp.sum())

            if not checked:
                # assumption 1: ref base matches B73 v5
                ds = d[snp].head(20000)
                okref = sum(seq[pp_ - 1] == r.upper() for pp_, r in zip(ds["pos"], ds["ref"]))
                frac_ref = okref / max(len(ds), 1)
                # assumption 2: pool_counts is alt/total, summing to the a and n columns
                ok_sum = 0; tot = 0
                for pc, aa, nn in zip(ds["pool_counts"], ds["a"], ds["n"]):
                    pcs = parse_pools(pc)
                    if not pcs:
                        continue
                    tot += 1
                    sa = sum(v[0] for v in pcs.values()); sn = sum(v[1] for v in pcs.values())
                    ok_sum += (str(sa) == str(aa) and str(sn) == str(nn))
                frac_sum = ok_sum / max(tot, 1)
                print(f"check on {os.path.basename(path)}: ref base = B73 v5 at {frac_ref:.1%} of {len(ds)} SNP sites; "
                      f"pool_counts sum to a/n at {frac_sum:.1%} of {tot} sites")
                print(f"  example pool_counts: {ds['pool_counts'].iloc[0][:120]}")
                if frac_ref < 0.98:
                    sys.exit("STOP: the sites' ref base does not match B73 v5 (other coordinates?)")
                if frac_sum < 0.95:
                    sys.exit("STOP: pool_counts is not alt/total per pool as assumed; look at the example above")
                checked = True

            keep = snp & (d["tier"] == a.tier)
            s["tier"] += int(keep.sum())
            keep &= d["flags"].isin([".", "", "NA"])
            s["noflag"] += int(keep.sum())
            keep &= d["isolated"]
            s["isolated"] += int(keep.sum())
            h = handles[p]
            for pos, r, al, pc in zip(d.loc[keep, "pos"], d.loc[keep, "ref"], d.loc[keep, "alt"], d.loc[keep, "pool_counts"]):
                st = pos - 1 - k_half
                win = seq[st:pos + k_half]
                if st < 0 or len(win) != 2 * k_half + 1 or win[k_half] != r.upper() or "N" in win:
                    continue
                s["ref_ok"] += 1
                alt_k = win[:k_half] + al.upper() + win[k_half + 1:]
                ca, cr = canon(alt_k), canon(win)
                if ca in seen_alt[p]:
                    s["dup_alt"] += 1
                    continue
                seen_alt[p].add(ca)
                pools_alt = ",".join(sorted(q for q, (x, _) in parse_pools(pc).items() if x > 0)) or "-"
                h["sites"].write(f"{chrom}\t{pos}\t{ca}\t{cr}\t{pools_alt}\n")
                h["alt"].write(f">a\n{alt_k}\n")
                h["ref"].write(f">r\n{win}\n")
                s["kmers"] += 1
        print(f"{chrom}: done ({len(seq):,} bp)", flush=True)
        del seq

    for p in plants:
        for k, fh in handles[p].items():
            fh.close()
        os.replace(os.path.join(a.out, "sites", f"{p}.sites.tsv.gz.tmp"), os.path.join(a.out, "sites", f"{p}.sites.tsv.gz"))
        for k in ("alt", "ref"):
            os.replace(os.path.join(a.out, "sets", f"{p}.{k}.fa.tmp"), os.path.join(a.out, "sets", f"{p}.{k}.fa"))
    sm = pd.DataFrame(summ)
    sp = os.path.join(a.out, "sets", f"{plants[0]}.summary.tsv") if a.no_pools else os.path.join(a.out, "bc1_1_summary.tsv")
    sm.to_csv(sp, sep="\t", index=False)
    print(sm.to_string(index=False))
    print(f"WROTE: {a.out}/sites, {a.out}/sets, {sp}")


if __name__ == "__main__":
    main()
