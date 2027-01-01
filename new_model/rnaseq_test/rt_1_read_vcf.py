#!/usr/bin/env python
"""
rnaseq_test / 1 - read counts per SNP and RNA sample from the BRB-seq VCF.

Input: the filtered joint VCF (GATK, PASS SNPs), on Hazel
  /rsstu/users/r/rrellan/BZea/brbseq/run_full/results/vcf/snps_pass.vcf.gz   (66,983 SNPs, 379 samples)
Output: <work>/rna_counts.npz (chrom, pos, ref, alt, samples). It holds the RNA genotypes, so it stays out of the repository.

  python rt_1_read_vcf.py /rsstu/users/r/rrellan/BZea/brbseq/run_full/results/vcf/snps_pass.vcf.gz <work>
"""
import gzip, os, sys
import numpy as np

vcf, work = sys.argv[1:3]
os.makedirs(work, exist_ok=True)
chrom, pos, R, A = [], [], [], []
with gzip.open(vcf, "rt") as f:
    for ln in f:
        if ln.startswith("##"):
            continue
        a = ln.rstrip("\n").split("\t")
        if ln.startswith("#CHROM"):
            samples = a[9:]; continue
        if "," in a[4]:
            continue
        fm = a[8].split(":"); ig = fm.index("GT")
        ia = fm.index("AD") if "AD" in fm else None; idp = fm.index("DP") if "DP" in fm else None
        r = np.zeros(len(samples), np.uint16); l = np.zeros(len(samples), np.uint16)
        for i, x in enumerate(a[9:]):
            p = x.split(":")
            if ia is not None and ia < len(p) and "," in p[ia]:
                u, v = p[ia].split(",")[:2]
                r[i] = int(u) if u != "." else 0; l[i] = int(v) if v != "." else 0
            elif idp is not None and idp < len(p) and p[idp].isdigit() and p[ig][:3] in ("0/0", "0|0"):
                r[i] = int(p[idp])
        chrom.append(a[0]); pos.append(int(a[1])); R.append(r); A.append(l)
np.savez_compressed(f"{work}/rna_counts.npz", chrom=np.array(chrom), pos=np.array(pos), ref=np.array(R), alt=np.array(A),
                    samples=np.array(samples))
print(f"{len(pos)} SNPs, {len(samples)} RNA samples")
