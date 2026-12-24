# final_script — BZea introgression calling

Each sequenced sample is a **pool of 6 BC2S3 plants from one plot (family)**, sequenced at about 0.8x, with no parental sequencing. B73 is the recurrent parent. The donors are teosinte: mexicana (Zx), parviglumis (Zv), diploperennis (Zd), luxurians (Zl) and huehuetenangensis (Zh). Landraces (Zm) are set aside for now.

**Introgressions are called from k-mers (steps 16–21).** The pool's reads are compared with B73 directly, without mapping. An HMM then runs along the genome on 100-kb windows. The SNP route (steps 01–15) is kept as a cross-check, and its outputs (sites, read counts, QC) are still used. All paths and settings are in `config.sh`, and every script reads them from there.

Contents:
1. [Run order](#1-run-order)
2. [Why k-mers, not mapped SNPs](#2-why-k-mers-not-mapped-snps)
3. [k-mer pipeline, steps 16–19](#3-k-mer-pipeline-steps-1619)
4. [The HMM, steps 20–21: model and every parameter](#4-the-hmm-steps-2021-model-and-every-parameter)
5. [Results: all 1,395 pools](#5-results-all-1395-pools)
6. [Validation](#6-validation)
7. [Open issues and next steps](#7-open-issues-and-next-steps)
8. [SNP route, steps 01–15 (cross-check)](#8-snp-route-steps-0115-cross-check)
9. [Requirements](#9-requirements)
10. [Association mapping, steps 25–27](#10-association-mapping-steps-2526)
11. [Phenotypes: SpATS BLUEs, step 28](#11-phenotypes-spats-blues-step-28)
12. [Joint multi-QTL model with per-taxon effects, step 29](#12-joint-multi-qtl-model-with-per-taxon-effects-step-29)
13. [Genes and GO terms in the QTL regions, step 30](#13-genes-and-go-terms-in-the-qtl-regions-step-30)
14. [Figures: k-mer scan and joint QTL side by side, step 31](#14-figures-k-mer-scan-and-joint-qtl-side-by-side-step-31)
15. [Population structure from k-mers (sourmash), step 32](#15-population-structure-from-k-mers-sourmash-step-32)

---

## 1. Run order

All jobs are Slurm. Submit them from `final_script/` (`mkdir -p logs` first). Activate the k-mer conda env (kmc, kmc_tools, kcftools, samtools) before submitting steps 16–21; jobs inherit it. Every step skips work that is already done, so resubmitting is safe.

```bash
cd final_script; mkdir -p logs; source config.sh
# ---- k-mer introgression calling (main) ----
sbatch 16_kmer_b73_unique.sh                                   # once: B73 single-copy 31-mers
N=$(awk -F'\t' 'NR>1 && ($2=="control"||$2=="donor")' ${D11}/pools.tsv | wc -l)
sbatch --array=1-$(( (N + 3) / 4 ))%50 17_kmer_windows.sh       # k-mer windows per pool (4 pools per task)
bash 18_kmer_check.sh                                          # missing pools, k-mers per pool
sbatch 19_kmer_donor_reference.sh                              # expected DONOR level from teosinte assemblies
N=$(awk -F'\t' 'NR>1 && ($2=="control"||$2=="donor") && $3!="Zm"' ${D11}/pools.tsv | wc -l)
J=$(sbatch --parsable --array=1-$(( (N + 29) / 30 )) 20_run_kmer_hmm.sh)   # HMM, 30 pools per task (SPREAD=1 by default)
J2=$(sbatch --parsable --dependency=afterok:$J 21_kmer_collect.sh)   # pick rho, calls, tracts, figures
J3=$(sbatch --parsable --dependency=afterok:$J2 22_kmer_stats.sh)
sbatch --dependency=afterok:$J2 23_introgression_viewer.sh       # interactive HTML figures (drop-downs by family)
sbatch --dependency=afterok:$J3 24_kmer_figures.sh              # result figures (PNG): observed vs expected
# ---- phenotypes (section 11): once, or when the fieldbooks change; ~35 min ----
sbatch 28_spats_blues.sh                                       # or locally: Rscript final_script/28_spats_blues.R
# ---- association mapping (section 10) ----
J4=$(sbatch --parsable --dependency=afterok:$J2 25_assoc_inputs.sh)   # dosage, SEG indicator, LOCO K, pheno
sbatch --dependency=afterok:$J4 26_assoc_scan.sh                       # GridLMM additive + dominance, all plots and per taxon
sbatch --dependency=afterok:$J4 --array=1-100 26_assoc_perm.sh         # 1,000 permutations per trait and scope
bash 26_assoc_summary.sh                                               # after both: thresholds, top windows, plots
bash 27_assoc_genes.sh                                                 # peaks and the B73 v5 genes in them
N=$(wc -w <<< "$TRAITS"); sbatch --dependency=afterok:$J4 --array=1-$N 29_joint_qtl.sh   # joint QTL model, per-taxon effects (section 12)
```

Steps 01–15 are in [section 8](#8-snp-route-steps-0115-cross-check).

---

## 2. Why k-mers, not mapped SNPs

The SNP HMM (step 14) gave too little donor, and more SEG than DONOR. Read counts in one known Zd DONOR tract show why: PN13_SID1199, chr2:22.1–25.3 Mb, compared with a B73 region of the same size and normalized with a B73 control.

| What is kept in the donor tract | Share of expected |
|---|---|
| Reads that map there at all | 34% |
| + MAPQ ≥ 30 | 30% |
| Bases, MAPQ 30, no `-C 50`, no BAQ | 25% |
| Bases with `-C 50` + BAQ (the ANGSD settings used) | **11%** |
| Same filters in a B73 region | ~96% |

Three problems follow, and they hit DONOR and SEG (het) regions hardest:

1. **Donor reads are lost (reference bias).** About 2/3 of donor reads don't map to the region; much of that is donor sequence with no counterpart in B73. `-C 50` and BAQ then remove another ~60% of the donor bases that do map: they lower the score of reads with mismatches, and a read carrying a teosinte allele has extra mismatches by definition. ALT reads are lost first, so **DONOR (BB) looks mixed and is called SEG, and SEG loses its ALT reads and is called B73.**
2. **Too few reads per site.** At 0.8x most SNPs have 0 or 1 read. One read shows one allele, so a het site looks homozygous, and a single error read looks like a het.
3. **Pools aren't diploid.** A pool's ALT fraction can be anything from 0 to 1 (e.g. 5/12 in a SEG region). Diploid genotype callers (0 / ½ / 1) mislabel these mixtures.

---

### 2.1 Prior work

Finding introgressions by counting reference k-mers in windows, without mapping, was developed in wheat: **IBSpy** (Uauy lab; Quiroz-Chávez 2023; einkorn introgressions in bread wheat, Ahmed et al. 2023) and **KCFtools** (Selvanayagam et al. 2026, *Bioinformatics*, doi:10.1093/bioinformatics/btag354), which we use for the window counts. We did not use IBSpy itself; it is cited because it introduced the approach. k-mers are counted with KMC 3 (Kokot et al. 2017); DONOR levels come from PanAnd-1.0 teosinte assemblies (Stitzer et al. 2025) downloaded from MaizeGDB. What we added: low-coverage pools, the three-state pool model with per-window DONOR levels, and the HMM on the NAM map. Full references are in the [top-level README](../README.md).

### 2.2 How k-mers fix each problem

| Problem | How the k-mer approach avoids it |
|---|---|
| **1. Donor reads are lost** | No mapping. Raw reads are counted as k-mers and only the presence of B73 k-mers is checked, so donor reads can't be filtered away. |
| **2. Too few reads per site** | No per-site calls. Each 100-kb window adds up ~32,000 k-mers, so r is measured from thousands of positions at once. |
| **3. Pools aren't diploid** | The model is built for pools: DONOR = d, SEG = d + (1 − d)·g(f), averaged over Binomial(12, ½) donor fractions of a 6-plant family. |

**Telling DONOR from SEG.** It no longer depends on allele ratios at single sites, which reference bias distorts. It depends on the window's **level**: in a Zd example, DONOR ≈ 0.27 and SEG ≈ 0.66, with B73 = 1. The DONOR level is measured from teosinte genomes, not guessed.

**What we saw in our data:**
- **SEG matches the expectation:** 6.4% observed vs 6.25% expected (family bootstrap p = 0.26).
- **Plant-level het matches Mendel:** AB 3.2% vs 3.1%. So the k-mer calls don't inflate het, which is the classic failure.
- **Fewer broken tracts:** the SNP route broke tracts into many short SEG pieces (44–69% of its SEG tracts were under 1 Mb) and turned DONOR into SEG when its donor-allele model drifted. In two Zd pools it reported 17% donor where the k-mers find 3–7%.

---

## 3. k-mer pipeline, steps 16–19

**Idea.** Take a 100-kb window of B73. Count how many of its **single-copy** 31-mers (k-mers that occur exactly once in the whole B73 genome) appear in a pool's reads.
- **B73 regions:** the count is what a B73 pool of the same depth gives.
- **Donor regions:** every SNP, indel or missing sequence in the donor removes the B73 k-mers that overlap it, so the count drops.

Repeats are left out because they're present in every genome, donor or not. With repeats included, a fixed donor tract scored 0.91. With single-copy k-mers only, it scores 0.20.

| Step | Script | What it does | Output |
|---|---|---|---|
| 16 | `16_kmer_b73_unique.sh` | Counts all 31-mers in B73 v5 (KMC) and keeps those that occur once (`kmc_tools transform -ci1 -cx1`). That's 680 M of 817 M (83%). Also writes the chr1–10 FASTA. | `${KMER_DIR}/B73_uniq.kmc_*`, `B73_chr1-10.fa` |
| 17 | `17_kmer_windows.sh` | Per pool: (1) KMC count of the trimmed paired reads, `-ci1` (at 0.8x most k-mers are seen once); (2) keep k-mers single-copy in B73 (`kmc_tools simple … intersect`); (3) dump and recount with `kmc`, because KCFtools reads only the KMC2 format; (4) `kcftools getVariations` on 100-kb windows of chr1–10. | `${KMER_DIR}/windows/<SAMPLE>.tsv.gz` (`observed_kmers` per window) |
| 18 | `18_kmer_check.sh` | Pools without output, missing FASTQs, k-mers per pool | `${KMER_DIR}/kmer_pool_qc.tsv` |
| 19 | `19_kmer_donor_reference.sh` | Scores B73 and 8 teosinte genome assemblies (PanAnd-1.0, from MaizeGDB) like pools. Per window, d = the share of B73 single-copy k-mers present in that taxon's genome: the level a fixed donor tract should show. | `${KMER_DIR}/donor_ref/<NAME>.tsv.gz` |

**Inputs:**
- Reads: `FASTQ_DIR/filtered_S<plate>/<SAMPLE>/<SAMPLE>_paired_R1/R2.fq.gz`
- Assemblies: `DONOR_ASSEMBLIES` in `config.sh`
- Outputs go to `KMER_DIR=/share/maize/ntanduk/kmer`.

**Disk:**
- Temporary: ~25 GB per running pool (17), deleted after each pool.
- Pool read databases: ~2–3 GB each, deleted unless `KMER_KEEP_KMC=1`.

**Expected DONOR level from the assemblies (step 19), whole genome:**

| Taxon | Assemblies | d (genome) | d per window, median (10–90%) |
|---|---|---|---|
| Zv | TIL01, TIL11 | 0.43, 0.44 | 0.38 (0.15–0.79) |
| Zx | TIL18, TIL25 | 0.38, 0.37 | 0.32 (0.13–0.67) |
| Zh | RIMHU001 | 0.34 | 0.30 (0.14–0.55) |
| Zd | Gigi, Momo | 0.26, 0.28 | 0.23 (0.13–0.42) |
| Zl | RIL003 | 0.26 | 0.22 (0.13–0.40) |

Zv shares the most single-copy k-mers with B73, and Zd and Zl the fewest, which fits the Zea phylogeny. In the 44-pool test, the level observed in pools' DONOR windows matched their taxon's assembly value. For example, Zh pools were at 0.22–0.32 against an assembly value of 0.26–0.31, with a window-by-window correlation of up to 0.8.

---

## 4. The HMM, steps 20–21: model and every parameter

A plain-language walk-through (states, emissions, transitions, worked examples, what is fitted where) is in the top-level README: [The HMM in detail](../README.md#the-hmm-in-detail). This section has the technical details.

**Code:**
- `22_kmer_stats.py` (step 22): observed vs expected tests, run by `22_kmer_stats.sh`.
- `23_introgression_viewer.py` (step 23): interactive HTML figures, run by `23_introgression_viewer.sh`.
- `24_kmer_figures.py` (step 24): result figures (observed vs expected overall, by taxon, family, chromosome; donor share per pool), run by `24_kmer_figures.sh`.
- `20_kmer_hmm.py` (per pool), run by `20_run_kmer_hmm.sh` (30 pools per array task).
- `21_kmer_collect.py`, run by `21_kmer_collect.sh`.

The HMM itself is Nirwan's BC2S3 HMM. `20_kmer_hmm.py` imports these functions unchanged from `14_hmm_pooled.py`:
- `read_map` / `interp_cm`: NAM genetic map
- `haldane_theta`
- `build_A`: transitions
- `forward_backward`

**Only the emission is new.**

### 4.1 Observation per window

1. **Scale the pool:** N = the pool's single-copy k-mer count in the window ÷ the pool's genome-wide median.
2. **Build the reference:** a non-negative least-squares fit (`scipy.optimize.nnls`) of the B73 controls' scaled counts to this pool. A control is never part of its own reference. The fit is redone without windows below 1 − 2σ until it stops changing, so donor windows don't pull the reference down.
3. **Score:** r = N / reference, rescaled so the B73-like windows have median 1. **r = 1 means "looks like B73".**
4. **Skip:** windows with fewer than 2,000 B73 single-copy k-mers, or where the controls' median scaled count is below 0.2.

#### How r is calculated: a worked example

An average window in a typical Zd pool. The numbers are genome-wide averages from our data, rounded; real windows vary around them.

**Step 1: which k-mers are counted (B73 reference).** The B73 reference has 680 M single-copy k-mers in 21,330 windows, so an average window has **~32,000** (step 16). This is the same for every pool and every taxon.

**Step 2: how many a B73 sample at this depth finds (B73 controls).** At 0.8x many parts of the window are not covered by any read, so a sample finds only part of the 32,000. A typical pool contains about 200 M of the 680 M single-copy k-mers, i.e. **about 30%** (plate averages range from 109 M to 245 M; see the plate table under Results). So in this window our B73 control samples, rescaled to the pool's depth, find about 30% × 32,000 ≈ **9,600**. That's the expected count. It depends on the pool's depth, not on its taxon.

**Step 3: r = what our pool found ÷ the expected count.**

| Our pool in this window is… | k-mers found | r |
|---|---|---|
| B73 (all plants AA) | ~9,600 | 9,600 / 9,600 ≈ **1.0** |
| DONOR (all plants BB, Zd) | ~2,600 | 2,600 / 9,600 ≈ **0.27** |
| SEG (about half B73, half donor) | ~6,300 | 6,300 / 9,600 ≈ **0.66** (below) |

**Where the DONOR level comes from (step 19).** We take the complete Zd genome assemblies (Gigi and Momo, PanAnd-1.0 from MaizeGDB) and count how many of the window's ~32,000 B73 k-mers appear anywhere in them. Genome-wide it's 27% (Gigi 0.26, Momo 0.28), i.e. about 8,600 of 32,000: **d = 0.27**. A pool that is all Zd in this window can only find that 27%, so it finds 0.27 × 9,600 ≈ 2,600 and its expected r is 0.27. A real example: the Zd tract of PN13_SID1199 (chr2:22–25 Mb, section 2) has r ≈ 0.20, where the Zd assemblies give 0.26.

d depends on the taxon and on the window:
- **Taxon:** genome-wide Zd 0.27, Zl 0.26, Zh 0.34, Zx 0.37 and Zv 0.43. Zv is closest to maize, so it keeps the most.
- **Window:** for Zd, the per-window median is 0.23, and 80% of windows are between 0.13 and 0.42. The HMM uses each window's own d.

Sequencing the **actual donor parents** of our lines would have been better, because d would then be measured on the plants our lines came from. We don't have them, so we use the MaizeGDB assemblies of the same taxa.

**Why SEG falls in between.** In a SEG region the pool is a mix of B73 and donor chromosomes. Split the window's k-mers in two:
- **Shared with the donor (27%):** every chromosome carries them, so they're found as often as in a B73 sample (ratio 1.0).
- **Missing from the donor (73%):** only the B73 chromosomes carry them, about half the chromosomes, so they get about half the reads. Half the reads doesn't mean half the k-mers found, because at low depth many k-mers are missed either way:
  - A B73 sample at this depth finds **30%** of the k-mers. From the coverage formula (the chance a k-mer is seen at coverage c is 1 − e^(−c)), that means a k-mer coverage of c = 0.36.
  - With half the reads (c = 0.18), it finds 1 − e^(−0.18) = **16%**.
  - So these k-mers are found 16.3 / 30 = **0.54** times as often as in a B73 sample. That ratio is **g**.

So r(SEG) = 0.27 × 1.0 + 0.73 × 0.54 ≈ **0.66**.

In general, r(SEG) = d + (1 − d) × g. g depends on the pool's depth, so each pool gets its own. The HMM doesn't assume exactly half donor. It averages over the possible donor fractions of a 6-plant pool (1/12 to 11/12), weighted by Binomial(12, ½), the 1:2:1 segregation summed over 6 plants.

**Then the HMM** compares each window's r with these three expected levels (B73 ≈ 1, SEG ≈ 0.66, DONOR ≈ d). It allows for each pool's noise and takes neighbouring windows into account, using the genetic map, to call the most likely state.

### 4.2 States and emissions

| State | Meaning in a pool of 6 plants | Emission for r |
|---|---|---|
| B73 | all plants B73/B73 | Normal(1, σ_w) |
| SEG | the family still segregates here: each plant can be AA, AB or BB (1:2:1) | mixture below |
| DONOR | all plants donor/donor (BB) | Normal(a·d_w, σ_w) |

**SEG is a pool state, not "het".** In a SEG region the family's BC2S2 parent was AB, so each of the 6 plants is AA, AB or BB. A SEG pool holds on average ¼ AA, ½ AB, ¼ BB plants, but the exact mix varies (e.g. 2 AA, 3 AB, 1 BB); the SEG emission averages over every possible mix. Plant genotypes from pool states: AA = B73 + SEG/4, AB = SEG/2, BB = DONOR + SEG/4.

**How the pools were sampled, and why SEG looks the way it does.**
- BC2 plants were selfed three times: BC2 → BC2S1 → BC2S2 → BC2S3. Each plot (family) is grown from the seed of one BC2S2 plant.
- One leaf each was taken from 6 different BC2S3 plants of the plot and pooled into one sample. These 6 plants are siblings, not copies of one plant: each got its own two gametes from the BC2S2 parent.
- Where the BC2S2 parent was AA, all 6 plants are AA (pool state **B73**). Where it was BB, all 6 are BB (**DONOR**). Where it was AB, each plant is independently AA, AB or BB with chance ¼, ½, ¼ (**SEG**).
- So in a SEG region the pool carries k donor copies out of 12 (6 plants × 2), with k ~ Binomial(12, ½). That is the mixture the HMM uses.

**Can we tell which plants are AA, AB or BB in a SEG region?** No, not from this data. The 6 leaves are ground into one sample, so a read doesn't say which plant it came from.
- **What the pool can tell:** roughly how many donor copies it carries, k out of 12. In principle k can be estimated per SEG tract, because a 10-Mb tract has about 100 windows. Right now the HMM averages over all possible k and doesn't report one.
- **Even an exact k doesn't give the genotypes.** For example, 6/12 could be 6 AB plants, or 3 AA + 3 BB, or 2 AA + 2 AB + 2 BB.
- **The estimate is only as good as the family's DONOR level d**, because r(SEG) = d + (1 − d)·g(k/12).
- **k can change inside a tract.** The 12 gametes recombine independently, so a plant can be AA at one end of a SEG tract and AB at the other.
- **Leaves are not equal.** Leaf size and DNA yield differ, so a plant's share of the reads isn't exactly 1/6. This adds noise to k.
- **To get plant genotypes:** genotype single plants, or seed of that family, e.g. with a few KASP markers inside the SEG tracts, or skim-sequence single plants from a subset of families.

- **d_w:** the expected DONOR level of the pool's taxon in that window: the mean of that taxon's assemblies (step 19).
- **a:** a per-pool scale that allows for the pool's donor plant differing from the assemblies. Fitted per pool by maximum likelihood on a grid: the HMM is run with each a in `--scale_grid` (0.5–1.8), the forward algorithm gives the total log-likelihood over all chromosomes, and the best a is kept (separately for each ρ).
- **SEG:** a family segregating 1:2:1 at a locus gives each plant 0, 1 or 2 donor copies, so the pool's donor copies ~ **Binomial(2n, ½)**, with n = 6 plants. The pool's donor fraction is f = k/12, k = 1–11, with binomial weights. k-mers the donor lacks come only from the B73 part of the pool, so SEG for fraction f gives Normal(d_w + (1 − d_w)·g(f), σ_w), where:
  - g(f) = (1 − e^(−(1−f)λ)) / (1 − e^(−λ)) (Lander–Waterman: the share of k-mers seen at coverage λ is 1 − e^(−λ))
  - λ = the pool's k-mer coverage, from the median share of single-copy k-mers it sees.
- **σ_w:** the pool's robust SD of r in B73 windows × how much the controls disagree in that window relative to a typical window (clipped to 0.5–3×). Robust SD = 1.4826 × MAD, where MAD = median of |r − 1| over the B73-like windows. It equals the SD for normal noise but ignores the few introgressed or junk windows.
- **Outliers:** every state has a 2% chance that the window is junk (uniform on 0–2), a contamination term so one odd window can't give near-certain evidence. 2% is chosen, not estimated. In the 10 B73 controls (44-pool test), 0.77% of windows are > 3σ from 1 (normal: 0.27%) and 0.10% are > 4σ (normal: 0.006%), so real outliers are well under 2%.
- **DONOR-level uncertainty, `--d_spread` (`SPREAD=1`, the default since 15 Nov 2026):** our donor plant isn't an assembly plant, so in each window the DONOR level is uncertain by τ_w = how much the taxon's two assemblies disagree there (SD × √1.5, averaged over ±5 windows). DONOR sd = √(σ_w² + (a·τ_w)²); SEG sd = √(σ_w² + ((1 − g)·a·τ_w)²). Mean τ: Zv 0.18, Zx 0.16, Zd 0.06; Zh and Zl have one assembly, so τ = 0. B73 controls get the Zv τ, the widest, as a worst case. See section 5.7.

### 4.3 Transitions and decoding (unchanged from step 14)

- **Genetic distance:** cM interpolated at window midpoints from the NAM map (`genetic_maps/`), converted to θ with Haldane.
- **Switching:** probability s = ρ·θ (clamped to 1e-12–0.25). The new state is chosen in proportion to the prior π.
- **Chains:** each chromosome is its own chain.
- **Decoding:** forward–backward, then the most likely state per window.

### 4.4 ρ is fitted

- **ρ:** step 20 runs every pool over a ρ grid and saves the log-likelihood. Step 21 sums it over donor pools that are not NOISY and uses the best ρ for every pool. This is the same as estimating the number of generations in local-ancestry HMMs (e.g. Ancestry_HMM).
  - Best: **ρ = 1.5**, from 1,292 pools; the 44-pool test also gave 1.5.
  - Alone, each taxon would pick ρ = 1 (Zd, Zh, Zl) or 2 (Zv, Zx).

### 4.5 All parameters

| Parameter | Value | Where | Source / justification |
|---|---|---|---|
| k-mer size | 31 | `KMER_K` | standard (KMC, KCFtools) |
| Window | 100 kb | `KMER_WINDOW` | ~32,000 single-copy k-mers per window on average (680 M / 21,330) |
| Single-copy | count = 1 in B73 v5 | step 16 | removes repeats |
| KMC minimum count | 1 | steps 17, 19 | at 0.8x most k-mers are seen once |
| Reference fit | NNLS of B73 controls, refit without windows below 1 − 2σ | `--cut_sigma 2` | robust; no fixed cutoff |
| σ | 1.4826 × MAD, per pool; × controls' spread per window (0.5–3) | 20 | robust SD |
| Outliers | 2% | `--eps` | robust mixture; chosen, controls show well under 2% real outliers |
| DONOR level | assembly d_w × a | step 19 + 20 | measured from teosinte genomes |
| DONOR-level uncertainty τ_w | SD of the taxon's two assemblies × √1.5, ±5 windows | `SPREAD=1` (`--d_spread`) | our donor plants differ from the assembly plants (section 5.7) |
| a (per pool) | grid 0.5–1.8; fitted median 0.9–1.0 in every taxon | `--scale_grid` | donor plant ≠ assembly plant |
| Plants per pool | 6 | `KMER_PLANTS` | sampling design |
| SEG fractions | k/12, k ~ Binomial(12, ½) | 20 | Mendelian 1:2:1 summed over 6 plants |
| Prior π (and start) | B73 0.844, SEG 0.0625, DONOR 0.094 | `--prior` | expected state of a BC2S3 **family** = genotype of its BC2S2 parent (section 5.1) |
| ρ | grid 0.25–8; fitted **1.5** | `--rho_grid`, step 21 | maximum likelihood over all pools |
| NOISY flag | σ > 0.15 | `KMER_NOISY_SIGMA` | left out of the ρ fit and the means |
| Skipped taxa | Zm | `KMER_SKIP_GROUPS` | no landrace assembly yet |
| Min. single-copy k-mers per window | 2,000 | `--min_b73_kmers` | drops near-empty windows |

### 4.6 Outputs (`${KMER_DIR}/introgression_spread/`, from step 21; first method: `introgression/`)

- `pool_summary.tsv`: `SAMPLE ROLE GROUP SIGMA FLAG PARAM_KIND PARAM FRAC_B73 FRAC_SEG FRAC_DONOR DONOR_SHARE N_TRACTS`. DONOR_SHARE = FRAC_DONOR + ½ FRAC_SEG.
- `tracts_all.tsv.gz`: `SAMPLE GROUP CHROM START END STATE`
- `rho_loglik.tsv`: log-likelihood by ρ (all pools and per taxon)
- `blocks_<GROUP>.pdf`: one page per pool. Blue = B73 (all plants AA), yellow = SEG (plants AA, AB or BB), red = DONOR (all plants BB). Colorblind-safe.
- `introgression_viewer.html` (step 23): interactive page with drop-downs by taxon → family → pool, a family view that lines up all pools of a family, hover details, and SVG/PNG download. Also copied to `figures/introgression_viewer_round<N>.html` to commit.
- `family_summary.tsv`: family = first two pedigree fields, e.g. `Zd.0010_P2`. Pedigree names (corrected by the PI, December 2026): in `Zv.0200_P3_P2_P1.1.1.1`, `Zv.0200` = accession, `P3` = teosinte plant (and its F1 seed), `P2` = F1 plant (and its BC1 seed), `P1` = BC1 plant (and its BC2 seed), `.1.1.1` = BC2, BC2S1 and BC2S2 plants. So a "family" here is a **teosinte-plant family**: all pools from one teosinte plant, which can hold several F1 plants with different teosinte haplotypes (this file called it an F1 family before 24 Dec 2026). All pools from one F1 plant, which share one teosinte haplotype, share the first three fields (`Zd.0010_P2_P3`). Built from `pool_summary.tsv` and `SAMPLE_META` (command in section 5.5).
- Per-pool HMM results for every ρ: `${KMER_DIR}/hmm/<SAMPLE>.npz`.

---

## 5. Results: all 1,395 pools

1,385 donor pools (Zm skipped) and 10 B73 controls. Current method (`SPREAD=1`), run of 15 Nov 2026. The first method's numbers (round 0) are in section 5.7.

### 5.1 Expected for BC2S3: one plant vs one pool

Both views give the same **12.5% donor alleles**. They differ in how that 12.5% is split, because a pool is a whole family, not one plant.

**One BC2S3 plant** (top-level README). At BC2, 25% of the genome is het. Three rounds of selfing leave 1/8 of that het:

| B73/B73 | het | donor/donor | donor alleles |
|---|---|---|---|
| 85.94% | 3.13% | 10.94% | 10.94 + ½ × 3.13 = **12.5%** |

**One pool (6 plants of one BC2S3 family)**, which is what we sequence. A plot is the S3 progeny of one BC2S2 plant, so a region's state in the pool is that parent's genotype. After two selfs, 1/4 of the BC2 het regions are still het:

| Pool state | Parent (BC2S2) genotype | Expected | Plants in the pool |
|---|---|---|---|
| B73 | B73/B73 | 75% + 25% × 3/8 = **84.4%** | all AA |
| SEG | het | 25% × 1/4 = **6.25%** | mix of AA, AB, BB (1:2:1); pool is ~50% donor |
| DONOR | donor/donor | 25% × 3/8 = **9.4%** | all BB |
| donor alleles | | 9.4 + ½ × 6.25 = **12.5%** | |

So **SEG is not "het"**: a SEG region holds about 25% AA, 50% AB and 25% BB plants. The plant-level het fraction (3.13%) is the AB plants inside SEG regions: 6.25% × ½. Plant-level TT (10.94%) = DONOR (9.4%) + the BB plants inside SEG regions (6.25% × ¼). Our HMM calls pool states, so it's compared with the pool table.

### 5.2 Non-noisy pools (σ ≤ 0.15): the main results

| Taxon | Pools | Mean share % | Median share % | Mean SEG % | Mean DONOR % | Median tracts |
|---|---|---|---|---|---|---|
| B73 controls | 10 | 0.1 | 0.1 | 0.1 | 0.0 | 2 |
| Zd | 227 | 5.6 | 4.7 | 5.1 | 3.0 | 7 |
| Zh | 61 | 8.2 | 7.8 | 5.7 | 5.3 | 9 |
| Zl | 98 | 7.2 | 6.5 | 6.8 | 3.8 | 9 |
| Zv | 333 | 8.4 | 8.0 | 6.5 | 5.1 | 15 |
| Zx | 573 | 9.0 | 8.5 | 6.5 | 5.8 | 15 |
| **All donors** | **1,292** | **8.1** | **7.5** | **6.2** | **5.0** | **13** |

**Donor share across non-noisy donor pools:**

| 10% | 25% | Median | 75% | 90% |
|---|---|---|---|---|
| 2.1% | 4.3% | 7.5% | 10.9% | 14.8% |

- 220 pools reach at least 12.5%.
- 115 pools are below 2%.
- 24 pools are above 20%.

### 5.3 Noisy pools (σ > 0.15): flagged, not trusted

| Taxon | Pools | Mean share % | Median share % | Mean SEG % | Mean DONOR % | Median tracts |
|---|---|---|---|---|---|---|
| Zd | 22 | 6.4 | 5.3 | 7.5 | 2.7 | 6 |
| Zl | 20 | 7.0 | 6.3 | 7.2 | 3.3 | 10 |
| Zv | 47 | 9.8 | 9.7 | 6.3 | 6.6 | 16 |
| Zx | 4 | 14.8 | 14.1 | 21.8 | 3.9 | 45 |
| **All** | **93** | **8.6** | **8.7** | **7.5** | **4.8** | **11** |

**All 1,385 donor pools together:** mean share 8.1%, median 7.6%, SEG 6.3%, DONOR 4.9%, median 13 tracts.

**NOISY is a sequencing-plate effect.**
- **The count:** 81 of the 93 noisy pools are on three plates, **PN11, PN13 and PN15**.
- **The cause:** those plates have the fewest single-copy k-mers per pool, i.e. the least sequencing depth. Each pool is a 100-kb-window count, so less depth means a noisier score r and a larger σ.
- **The table:** all plates, from step 18 (`kmer_pool_qc.tsv`) and step 21 (`pool_summary.tsv`). Pools are those run in the HMM, including B73 controls, without Zm.

| Plate | Pools | NOISY | Median σ | Mean single-copy k-mers per pool | NOISY by taxon |
|---|---|---|---|---|---|
| PN2 | 3 | 0 | 0.118 | 189 M | — (rest of PN2 is Zm, skipped) |
| PN3 | 87 | 3 | 0.089 | 192 M | Zx 3 |
| PN4 | 93 | 0 | 0.081 | 211 M | — |
| PN5 | 92 | 0 | 0.097 | 170 M | — |
| PN6 | 94 | 2 | 0.112 | 145 M | Zx 1, Zd 1 |
| PN7 | 91 | 0 | 0.081 | 213 M | — |
| PN8 | 92 | 0 | 0.087 | 199 M | — |
| PN9 | 95 | 2 | 0.112 | 162 M | Zl 2 |
| PN10 | 94 | 0 | 0.086 | 245 M | — |
| **PN11** | 93 | **34** | **0.130** | **150 M** | Zl 18, Zv 16 |
| PN12 | 95 | 4 | 0.095 | 211 M | Zv 4 |
| **PN13** | 88 | **23** | **0.140** | **115 M** | Zd 18, Zv 5 |
| PN14 | 94 | 1 | 0.090 | 207 M | Zd 1 |
| **PN15** | 93 | **24** | **0.138** | **109 M** | Zv 22, Zd 2 |
| PN16 | 95 | 0 | 0.084 | 214 M | — |
| PN17 | 96 | 0 | 0.082 | 217 M | — |

**Recommendation: resequence PN11, PN13 and PN15.**
- **Depth:** PN13 and PN15 have about half the k-mers of a typical plate (109–115 M vs ~200 M), and PN11 about 75%. On PN11, 37% of pools are NOISY.
- **Taxa:** the noisy pools are concentrated in a few taxa:
  - Zl, 18 of its 20 noisy pools (PN11)
  - Zd, 18 of 22 (PN13)
  - Zv, 43 of 47 (PN11, PN13, PN15)
- **Families:** some are almost entirely noisy, for example Zv.0240_P2 (11 of 13 pools) and Zl.0030_P2 (7 of 10).

**Until they're resequenced,** their calls stay flagged and are left out of the ρ fit, the means and the tests.

**The list of the 93 noisy pools** (sample, plate, taxon, σ): `sample_lists/resequence_noisy_kmer.txt`. A whole-plate rerun of PN11, PN13 and PN15 would also cover their non-noisy pools, which are low depth too.

### 5.4 Are we getting what we expect?

- **SEG matches.** Observed SEG is 6.23%, against an expected 6.25%.
- **DONOR is about half the expected value.** Observed DONOR is 5.0% against 9.4%, so the donor share is 8.1% instead of 12.5%. The shortfall is almost entirely in **fixed** donor segments. Two explanations remain:
  1. **Biology:** selection against plants homozygous for teosinte segments during selfing (plant type, flowering, seed set). Some lines also lost almost all donor (115 pools below 2%).
  2. **Model:** a real DONOR block called SEG where the line's donor plant differs from the assemblies. This happens most in Zv and Zx. The current method reduces it (section 5.7), and it can't explain the deficit in Zd, where the assemblies agree.
- **The low share isn't a mapping artifact.** The k-mer route never maps reads, and it gives the same shares as the SNP route for pools where the SNP route is reliable (section 6).
- **By taxon:** Zd is lowest (5.6%), and Zh, Zv and Zx highest (8–9%). Two families reach the expected 12.5% (Zx.0390_P2, Zx.0130_P1), and Zx.0560_P2 is close (12.0%).
- **Family means** range from 2.7% to 12.7% (98 families). See `family_summary.tsv`.

### 5.5 Plant genotypes and the statistical test (step 22)

**From pool states to plant genotypes.** A SEG region is a family segregating 1:2:1, so its plants are ¼ AA, ½ AB and ¼ BB. Each pool's state fractions therefore give the expected genotype mix of its plants:

- AA = B73 + ¼ SEG
- AB = ½ SEG
- BB = DONOR + ¼ SEG
- donor alleles = BB + ½ AB

These are expected plant fractions; single plants inside a pool can't be genotyped.

**The test.** Pools of one family share their donor segments, so they are not independent. The unit is therefore the **family**:
- 98 families, 1,292 non-noisy donor pools.
- The families are resampled with replacement, each with all its pools, 5,000 times (`22_kmer_stats.py`).
- 95% CI = the 2.5–97.5 percentiles.
- Two-sided p = 2 × the share of resamples on the far side of the expected value.

**Two kinds of measure:**
- **Amounts:** SEG, DONOR, AB, BB and donor alleles, as shares of the genome.
- **Ratios:** the share of the remaining donor that is still segregating, SEG/(SEG+DONOR), and its plant-level version, AB/(AB+BB) = the share of donor-carrying plants that are het. These ask how the donor that is present is split between het and homozygous, regardless of how much donor there is in total.
  - Example: expected AB = 3.13%, BB = 10.94%, so AB/(AB+BB) = 3.13 / 14.07 = 22.2% (22 of every 100 teosinte-carrying plants are het). Observed 3.12 / (3.12 + 6.51) = 32.4%.
  - Random loss of donor (drift) lowers AB and BB together and leaves the ratio at 22%; only losing BB plants faster than AB plants raises it.

**All taxa (98 families, 1,292 pools):**

| Measure | Observed | 95% CI | Expected BC2S3 | p |
|---|---|---|---|---|
| SEG (pool) | 6.23% | 5.92–6.57 | 6.25% | 0.93 |
| AB (plant) | 3.12% | 2.96–3.29 | 3.13% | 0.93 |
| DONOR (pool) | 4.95% | 4.55–5.36 | 9.38% | < 0.0002 |
| BB (plant) | 6.51% | 6.07–6.96 | 10.94% | < 0.0002 |
| Donor alleles | 8.07% | 7.58–8.57 | 12.50% | < 0.0002 |
| **AB/(AB+BB)** | **32.4%** | 31.1–33.6 | 22.2% | < 0.0002 |
| SEG/(SEG+DONOR) | 55.7% | 53.9–57.6 | 40.0% | < 0.0002 |

**By taxon:**

| Taxon | Families | Pools | AB (plant) | BB (plant) | Donor alleles | AB/(AB+BB) |
|---|---|---|---|---|---|---|
| Zd | 6 | 227 | 2.56% | 4.32% | 5.60% | 37.2% (35.4–39.0) |
| Zh | 2 | 61 | 2.87% | 6.73% | 8.16% | 29.9% |
| Zl | 5 | 98 | 3.40% | 5.46% | 7.16% | 38.4% (36.4–41.3) |
| Zv | 40 | 333 | 3.25% | 6.75% | 8.38% | 32.5% (30.1–34.8) |
| Zx | 45 | 573 | 3.24% | 7.39% | 9.01% | 30.5% (29.1–31.9) |
| *Expected* | | | *3.13%* | *10.94%* | *12.50%* | *22.2%* |

BB, donor alleles and AB/(AB+BB) differ from the expectation at p < 0.0002 in every taxon. Zh (2 families), Zl (5) and Zd (6) have few families, so their intervals are less reliable. These families are teosinte plants (step 22 `--family_level teosinte`; files `stats_overall_teosinte_plant.tsv`, `stats_by_chrom_teosinte_plant.tsv`, which gives the same measures per chromosome). Step 22 now groups by F1 plant by default (`stats_overall.tsv`, `stats_by_chrom.tsv`; 388 F1 plants: Zd 28, Zh 10, Zl 19, Zv 151, Zx 180). By F1 plant the overall numbers are the same; Zh's SEG (p = 0.52) and Zl's (p = 0.23) no longer differ from the expectation, Zd's still does (p = 0.0002). The main README (2.8) uses the F1-plant numbers.

**What it shows.**
- **Het is as expected.** AB (3.12%) and SEG (6.23%) don't differ from the BC2S3 expectation (p = 0.93).
- **Homozygous donor is missing.** BB is 6.5% instead of 10.9%, and DONOR is 5.0% instead of 9.4%. That loss is the whole shortfall in donor alleles (8.1% vs 12.5%).
- **A larger share of the remaining donor is het.** 32% of donor-carrying plants are AB, against 22% expected. AB itself is as expected (3.1%); the share rises only because BB fell. The same pattern holds in all five taxa.
- **This fits other work.** Lab mates' lines and TeoNAM reported more heterozygosity than expected after selection during selfing. Here, het is normal in absolute terms but strongly elevated relative to fixation.
- **Interpretation:** selection against plants homozygous for teosinte segments (BB) during the selfing generations. Recessive teosinte alleles that hurt plant type, flowering or seed set are exposed only in BB plants. Losing those plants removes fixed donor segments, while the same segments survive in heterozygotes.

**Why it is not a model artifact.**
1. **The prior works against it.** The HMM's prior π is the expected 84.4 / 6.25 / 9.4 split, which pulls calls toward the expectation. The departure happens in spite of it.
2. **SEG is not inflated.** If real DONOR were being called SEG, SEG would come out above 6.25%. It doesn't.
3. **The switching problem doesn't explain it.** SEG/DONOR switching occurs mainly in Zv and Zx, yet Zd and Zl, which have the least of it, show the strongest excess (37–38%). Reducing the switching (current method) moved AB/(AB+BB) only from 34.1% to 32.4%.
4. **No false donor.** The B73 controls are clean, so B73 regions are not turned into donor.

**Per chromosome (current method):** AB/(AB+BB) is 29–35% on every chromosome (expected 22%; all p < 0.0002). The BB deficit is genome-wide, not a few regions:

| chr1 | chr2 | chr3 | chr4 | chr5 | chr6 | chr7 | chr8 | chr9 | chr10 |
|---|---|---|---|---|---|---|---|---|---|
| 33.5% | 31.5% | 30.3% | 33.9% | 33.0% | 29.0% | 32.9% | 35.3% | 32.4% | 32.0% |

### 5.6 Family table

```bash
source config.sh; PS=${D21}/pool_summary.tsv; OUT=${D21}/family_summary.tsv
tr -d '\r' < "$SAMPLE_META" | awk -F'\t' -v out="$OUT" 'NR==FNR { if (FNR > 1) { split($2, a, "_"); fam[$1] = a[1] "_" a[2] }; next }
  FNR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  $h["ROLE"] == "donor" { f = ($h["SAMPLE"] in fam) ? fam[$h["SAMPLE"]] : "unknown"; n[f]++; grp[f] = $h["GROUP"]
    if ($h["FLAG"] == "NOISY") { noisy[f]++; next }
    k[f]++; sh[f] += $h["DONOR_SHARE"]; sg[f] += $h["FRAC_SEG"]; dn[f] += $h["FRAC_DONOR"]; tr[f] += $h["N_TRACTS"] }
  END { print "FAMILY\tTAXON\tPOOLS\tNOISY\tMEAN_SHARE\tMEAN_SEG\tMEAN_DONOR\tMEAN_TRACTS" > out
    for (f in n) if (k[f]) printf "%s\t%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.1f\n", f, grp[f], n[f], noisy[f], sh[f]/k[f], sg[f]/k[f], dn[f]/k[f], tr[f]/k[f] >> out }' - "$PS"
```

---

### 5.7 Method history: family DONOR levels, then DONOR-level uncertainty (current)

The top-level README has a shorter version of this: [What we changed and why](../README.md#what-we-changed-and-why).

#### Family DONOR levels (step 20b, rounds)

**Why.** In round 0 the DONOR level comes from the teosinte assemblies. Our lines' donor plants differ from those assembly plants, and in Zv and Zx that causes SEG/DONOR switching inside tracts. The idea was that every pool of a family carries the same donor haplotype. So where pools of the family are called DONOR, their score r there is the family's real DONOR level. Note (24 Dec 2026): the families used here (first two pedigree fields) are teosinte plants, not F1 plants, so one family can mix two teosinte haplotypes. That weakens this idea.

**How (`20b_family_levels.py`).** For each pool and window, using the previous round's calls at its best ρ and only non-noisy pools:
- n = the number of the **other** pools of its family (leave-one-out) called DONOR in that window, and m = their median r.
- level = (n·m + K·prior) / (n + K), with K = 3.
- prior = the family's median fitted scale × the taxon assembly level.

So windows with few DONOR pools stay close to the assembly level. A pool's own calls never set its own level.

Step 20 then uses this level, with a narrow per-pool scale (0.8–1.3). Rounds repeat until the calls stop changing; usually 2–3.

**This tried a BC1-sister route first, and it did not work.** k-mer depth in BC1 plants at 10–17x didn't separate het from B73/B73 windows, even after normalizing by the pooled B73 controls (about 5x): one broad hump of depth ratios, 0.6–1.4. The expected het drop (15–35%) is about the size of the window-to-window depth noise.

**Run** (each round after the previous round's 21):
```bash
sbatch --export=ALL,ROUND=1 20b_family_levels.sh
J=$(sbatch --parsable --export=ALL,ROUND=1 --array=1-$(( (N + 29) / 30 )) --dependency=afterok:<20b jobid> 20_run_kmer_hmm.sh)
J2=$(sbatch --parsable --export=ALL,ROUND=1 --dependency=afterok:$J 21_kmer_collect.sh)
sbatch --export=ALL,ROUND=1 --dependency=afterok:$J2 22_kmer_stats.sh
sbatch --export=ALL,ROUND=1 --dependency=afterok:$J2 23_introgression_viewer.sh
```
Outputs: `KMER_DIR/family_levels_fam1/`, `hmm_fam1/`, `introgression_fam1/` (round 2: `…fam2`).

**Round 1 result (15 Nov 2026): almost no change.**

| | Round 0 | Round 1 | Expected |
|---|---|---|---|
| SEG (pool) | 6.4% | 6.34% (p = 0.57) | 6.25% |
| DONOR (pool) | 4.6% | 4.70% | 9.38% |
| Donor alleles | 7.8% | 7.87% | 12.5% |
| AB (plant) | 3.22% | 3.17% (p = 0.57) | 3.13% |
| BB (plant) | 6.21% | 6.29% | 10.94% |
| AB/(AB+BB) | 34.1% | 33.5% (31–38% per taxon, every chromosome p < 0.0002) | 22.2% |
| Median tracts Zv / Zx | 21 / 21 | 20 / 19 | |
| Best ρ | 1.5 | 1.5 | |

- Only **0.27% of windows** changed state, mostly SEG → DONOR in Zv and Zx. 71 of 1,292 pools changed in more than 1% of windows, and 7 in more than 5% (e.g. PN15_SID1390, Zv: SEG 12.3% → 3.5%, DONOR 2.0% → 12.1%).
- **Why so little:** in a given window, a family has a median of only 1–2 *other* pools called DONOR. With K = 3, the family level stays close to the assembly level. Mean family level vs mean assembly level (`family_levels_fam1/summary.tsv`) agree to ~0.005 in every family.
- **A round 2 is not worth running:** the levels can't move much further with this little data per window.
- **The main conclusions don't depend on the round:** SEG and AB match the expectation; DONOR and BB are about half of it.

#### What causes the Zv/Zx fragmentation: our donor plants differ from the assembly plants

Round 1 tracts, non-noisy pools:

| Taxon | SEG tracts / pool | Median SEG tract | DONOR tracts / pool | SEG↔DONOR switches / pool | Short B73 gaps (< 1 Mb) inside introgressions |
|---|---|---|---|---|---|
| Zd | 5.2 | 7.3 Mb | 3.6 | 2.5 | 13% |
| Zh | 5.3 | 7.8 Mb | 4.7 | 3.2 | 9% |
| Zl | 6.1 | 8.4 Mb | 3.7 | 2.5 | 6% |
| Zv | 12.9 | 3.6 Mb | 10.3 | 10.6 | 27% |
| Zx | 12.2 | 3.3 Mb | 10.3 | 10.4 | 29% |

Zv and Zx have the same total SEG and DONOR as the other taxa, but cut into about twice as many pieces, with four times as many SEG↔DONOR switches. The viewer shows it, e.g. family Zv.0280_P1, PN15_SID1390 chr3.

The two assemblies of each taxon disagree on d much more in Zv and Zx (`donor_ref`, windows with ≥ 2,000 B73 k-mers):

| Taxon | Assemblies | Mean d | SD of the per-window difference | Windows where they differ by > 0.2 |
|---|---|---|---|---|
| Zd | Gigi vs Momo | 0.25 / 0.27 | 0.14 | 6.5% |
| Zv | TIL01 vs TIL11 | 0.42 / 0.43 | 0.25 | 28.3% |
| Zx | TIL18 vs TIL25 | 0.37 / 0.36 | 0.22 | 22.7% |

So in a quarter of Zv/Zx windows, two plants of the same taxon differ by more than 0.2 in d. Our lines' donor plant can be just as different from the assembly mean. In those windows the true DONOR level sits where the model expects SEG, or SEG sits where it expects B73, and the call flips. This fits *parviglumis* and *mexicana* being far more diverse than *diploperennis*.

#### The fix, now the current method: DONOR-level uncertainty (`--d_spread`, `SPREAD=1`)

 The model is told that in windows where the two assemblies disagree, the DONOR level (and so the SEG level) is uncertain. A window a bit above d then no longer looks strongly like SEG, and the HMM stays in DONOR instead of switching. First tested on the 44 batch pools (same code and settings, with and without the option):

| Group (pools) | SEG % | DONOR % | Tracts / pool | SEG↔DONOR switches / pool |
|---|---|---|---|---|
| Zv (6) | 7.18 → 6.64 | 7.45 → 8.05 | 26.0 → 16.2 | 15.8 → 6.7 |
| Zx (5) | 7.29 → 6.64 | 5.04 → 6.09 | 37.2 → 25.4 | 18.4 → 8.0 |
| Zd (5) | 4.44 → 4.46 | 1.42 → 1.43 | 6.8 → 6.4 | 0.6 → 0.6 |
| Zh (5), Zl (3) | unchanged | unchanged | unchanged | unchanged |
| B73 controls (10) | 0.07 → 0.13 | 0.00 → 0.01 | 1.3 → 2.0 | 0 → 0 |

- Zv/Zx switches drop by more than half and tracts by about a third. They are still above Zd (0.6), so some of the problem remains.
- In Zv/Zx about 0.5 pt of SEG moves to DONOR. Some of that could be real short SEG pieces absorbed into a neighbouring DONOR tract, but it's within the noise of the SEG total.
- Controls stay clean (largest: PN6_SID576, 0.56% SEG), even with the widest τ.
- Best ρ stays 1.5.
- Example: PN16_SID1473 chr4, a DONOR tract broken into 15 pieces, becomes one long DONOR tract with SEG at its start.

**All pools (15 Nov 2026), first method → current method, non-noisy pools:**

| Taxon | Tracts / pool | SEG↔DONOR switches / pool | Median SEG tract | Donor share |
|---|---|---|---|---|
| Zd | 8.8 → 8.4 | 2.5 → 2.2 | 7.0 → 7.2 Mb | 5.55 → 5.60% |
| Zh | 10.0 → 10.0 | 3.2 → 3.2 | 7.9 → 7.9 Mb | 8.16 → 8.16% |
| Zl | 9.8 → 9.8 | 2.6 → 2.6 | 8.5 → 8.5 Mb | 7.16 → 7.16% |
| Zv | 24.3 → 16.7 | 11.6 → 5.3 | 3.5 → 5.6 Mb | 8.00 → 8.38% |
| Zx | 23.8 → 17.2 | 11.8 → 6.1 | 3.1 → 4.6 Mb | 8.70 → 9.01% |
| B73 controls | 1.3 → 2.0 | 0 → 0 | | 0.04 → 0.07% |

| All 1,292 non-noisy pools | First method (round 0) | Round 1 (family levels) | Current method | Expected |
|---|---|---|---|---|
| SEG (pool) | 6.44% | 6.34% | **6.23%** (p = 0.93) | 6.25% |
| DONOR (pool) | 4.60% | 4.70% | 4.95% | 9.38% |
| Donor alleles | 7.82% | 7.87% | 8.07% | 12.5% |
| AB (plant) | 3.22% | 3.17% | **3.12%** (p = 0.93) | 3.13% |
| BB (plant) | 6.21% | 6.29% | 6.51% | 10.94% |
| AB/(AB+BB) | 34.1% | 33.5% | 32.4% | 22.2% |
| Best ρ | 1.5 | 1.5 | 1.5 | |

- **Windows changed:** 0.5%, mostly SEG → DONOR (0.35% of windows) and B73 → SEG (0.13%; mainly short B73 gaps inside tracts that are now filled). 185 of 1,292 pools changed in more than 1% of windows, 14 in more than 5%.
- **ρ:** the best ρ is still 1.5. Zv and Zx alone now prefer 1.5 instead of 2, which also fits less flipping.
- **Controls:** largest PN6_SID576, 0.56% non-B73 windows (donor share 0.28%). The other nine are ≤ 0.21%.
- **What remains:** Zv and Zx still switch about twice as often as the other taxa (5–6 vs 2–3 per pool). Two assemblies per taxon only partly capture how different our donor plants are (section 7).

**Run** (the default since 15 Nov 2026; `SPREAD=0` gives the first method):
```bash
N=$(awk -F'\t' 'NR>1 && ($2=="control"||$2=="donor") && $3!="Zm"' ${D11}/pools.tsv | wc -l)
J=$(sbatch --parsable --array=1-$(( (N + 29) / 30 )) 20_run_kmer_hmm.sh)
J2=$(sbatch --parsable --dependency=afterok:$J 21_kmer_collect.sh)
sbatch --dependency=afterok:$J2 22_kmer_stats.sh
sbatch --dependency=afterok:$J2 23_introgression_viewer.sh
```

## 6. Validation

- **B73 controls are clean.** All 10 have ≤ 0.56% non-B73 windows (donor share ≤ 0.28%) and 0–4 tiny tracts with the current method (≤ 0.26% with the first). This is a fair test: the k-mer route never uses the controls to filter sites, and each control is left out of its own reference.
  - The SNP route can't test this. Its site filter removed every site where the controls had an ALT read, so its controls are B73 by construction.
- **Known tracts are found.**
  - Zd PN13_SID1199 chr2:22–25 Mb: DONOR, r ≈ 0.20; the Zd assembly level there is 0.26.
  - Zv PN10_SID867 chr2:224–239 Mb: SEG, r ≈ 0.63. The reads confirm SEG: 55% of informative sites with 2+ reads have both B73 and ALT reads.
  - Boundaries agree with the SNP calls to within one 2-Mb bin.
- **Agreement with the SNP HMM,** in a 44-pool test (10 controls, 34 donors from all taxa):
  - The donor share is within ~1.5 points in 24 of 34 pools.
  - The disagreements have known SNP-side causes:
    - κ collapsing to 0.1–0.2 in two Zd pools (SNP 17% vs k-mer 3–7%)
    - Zm, which is too close to B73 for a teosinte panel
    - noisy pools

---

## 7. Open issues and next steps

1. **DONOR ↔ SEG switching inside tracts (Zv, Zx): reduced, not gone.** Cause: our donor plants differ from the assembly plants; two assemblies of the same taxon differ by > 0.2 in d in 23–28% of Zv/Zx windows (6.5% in Zd).
   - Tried: BC1 sisters (k-mer depth too noisy) and family levels (round 1; 0.27% of windows changed).
   - **Adopted:** DONOR-level uncertainty (`SPREAD=1`). It halves the switching; Zv/Zx still switch about twice as often as the other taxa (section 5.7).
   - **The real fix:** measure our own donor plants. If tissue of the teosinte donor parents exists, 10–20x short-read sequencing of each is enough; otherwise a few plants from the same accession's seed lot get much closer than the PanAnd plants. No assembly is needed: d_w is just the share of the window's B73 k-mers present in that plant's reads. F1 or BC1 plants don't work for this, because their B73 copy still carries the k-mers the donor lacks (section 5.7).
2. **Noisy plates (PN11, PN13, PN15):** resequence, or keep them flagged.
3. **Zm (landraces):** skipped. They need a maize-based DONOR level, e.g. from NAM founder assemblies.
4. **Shortfall in DONOR (5.0% vs 9.4%):** seen with every method and in every taxon, including Zd, where the levels are reliable. Each plot is one BC2S2 mother, and one plant was selected at every selfing step (PI), so selection against homozygous teosinte is the likely cause.
5. **Association mapping (section 10):** run the 1,000 permutations on the cluster; check the chr10 peak against ZmCCT10's B73 v5 position; repeat with the low-depth plates after resequencing.

---

## 8. SNP route, steps 01–15 (cross-check)

These steps produced the SNP sites, per-pool read counts, QC, site filters and a GL-based HMM. Use them as a cross-check and for SNP-level work. For introgression calls, use section 5.

```bash
# site discovery (already run; only to redo it)
sbatch 01_angsd_discovery_by_part.sh; bash 02_find_failed_parts.sh; sbatch --array=1-N%60 03_angsd_rerun_failed_split.sh
sbatch 04_merge_subparts.sh; sbatch 05_concat_parts_by_chr.sh; sbatch 06_rename_samples.sh
# read counts
bash submit_counts.sh test; bash submit_counts.sh rest; bash 08_check_unfinished.sh
# site filters + teosinte panel
sbatch 11_filter_sites.sh; sbatch --dependency=afterok:<11> 12_signal_check.sh
# SNP HMM
sbatch 13_extract_pool_gl.sh; sbatch --dependency=afterok:<13> 14_run_hmm.sh; sbatch --dependency=afterok:<14> 15_collect_hmm.sh
```

| # | Script | What it does | Output |
|---|---|---|---|
| 01–06 | `01_…` to `06_…` | ANGSD SNP discovery + GLs per part (`-GL 1 -doMajorMinor 1 -doMaf 1 -doBcf 1`, `-minMapQ 30 -minQ 20 -C 50 -baq 1 -only_proper_pairs 1`); reruns of failed parts; joined and renamed per chromosome | `06_per_chr_renamed/` |
| 07 | `07_make_site_tables.sh` + `07_polarize_to_b73.py` | Biallelic SNPs re-polarized to the B73 base; ANGSD `-sites` files | `07_sites/` |
| 08–09 | `08_angsd_counts_by_part.sh` + `08_counts_to_ad.awk`, `09_…` | B73/ALT read counts per pool (`-doCounts 1 -dumpCounts 4 -sites`) | `09_counts_by_chr/BZea_chrN.AD.bcf` |
| 10 | `10_counts_qc.sh` + `.R` | Per-pool QC | `10_qc/` |
| 11 | `11_filter_sites.sh` | Removes sites with ALT in clean B73 controls, depth outside 0.25–2× the median, >5% third base, or a panel allele mismatch; splits sites into in / not in the 227-plant teosinte panel (Schnable 2023) | `11_sites_filtered/` (7.51 M PASS, 2.59 M in panel; `pools.tsv`) |
| 12 | `12_signal_check.sh` + `.R` | Donor signal per taxon on panel sites | `12_signal_check/` |
| 13–15 | `13_extract_pool_gl.sh`, `14_run_hmm.sh` + `14_hmm_pooled.py`, `15_collect_hmm.*` | GL-based HMM | `15_introgression/` |

**How the SNP HMM (step 14) works:**
- **States:** B73 / SEG / DONOR. The pool likelihood comes from interpolating the GLs: L(p) = L0(2p−1)(p−1) + L1·4p(1−p) + L2·p(2p−1).
- **Donor ALT chance:** c = κ × panel AF, with κ learned per pool by multi-start EM.
- **Transitions:** NAM map transitions, ρ = 0.2.

**Results and limits:**
- **Results:** median donor share Zd 5.4%, Zh 8.0%, Zl 6.7%, Zv 8.9%, Zx 8.6%.
- **Limit 1:** it loses donor reads to mapping (section 2).
- **Limit 2:** κ can collapse.
- **Limit 3:** its control test is circular.

**Dropped:** steps 13b–15b, which used the BC1 family donor alleles (`union/*.donor_alleles.vcf.gz`) as SNP-level PALT. The family alleles were wrong at 7–11% of sites even in good pools, and the run lowered DONOR in every taxon. The scripts are kept but not used.

**QC decisions:** [`QC_NOTES.md`](QC_NOTES.md); lists in `sample_lists/`.

---

## 9. Requirements

- **k-mer route:**
  - KMC 3 (`kmc`, `kmc_tools`), KCFtools and samtools, in the conda env `/rsstu/users/r/rrellan/sara/nirwan_backup/ntanduk/kmer_env`
  - python3 with numpy, scipy and matplotlib (steps 20–21)
- **SNP route:** angsd, bcftools/htslib, awk, base R, python3 (standard library)
- **Slurm** for all jobs. No partition is set; uncomment `##SBATCH --partition=...` if needed.

---

## 10. Association mapping, steps 25–26

The introgression calls are the genotypes. Every plot (pool) gets, in every 100-kb window, the expected number of teosinte allele copies per plant: **0 (B73), 1 (SEG), 2 (DONOR)**. A SEG plot holds ¼ AA, ½ AB and ¼ BB plants, so on average 1 copy. The phenotype is the plot mean, so this is the right additive predictor.

**Inputs (step 25, `25_assoc_inputs.py`):**
- **Plots:** donor pools with a phenotype, low-depth (NOISY) pools dropped. Flowering time (DTS, DTA; spatially corrected BLUEs, `data/phenotypes/BZea_FloweringTime_spats_BLUE_weighted.csv`): 906 plots, 887 with k-mer calls, **829 used** (58 low-depth dropped). Zd 155, Zl 63, Zv 224, Zx 387; Zh has no phenotypes.
- **IDs:** the phenotype file's `Sequencing_ID` links each plot name to its pool.
- **Windows:** 21,309 of 21,330 have at least 20 plots carrying donor (`ASSOC_MIN_CARRIERS`); the median window has 88.
- **LOCO kinship:** for each chromosome, K = Z Z′ / p from the dosage of all windows on the *other* chromosomes (Z centred), scaled to mean diagonal 1. In BC2S3 lines on a B73 background, relatedness is mostly shared donor segments, which this captures, and the IDs match the genotypes by construction. (The earlier K from Beagle-imputed ANGSD SNPs is replaced.)
- **Why LOCO:** a K that includes the tested region absorbs the QTL (proximal contamination). DTS, two-year BLUEs, 1,284 plots, taxon fixed: LOCO K gives λ_GC 3.97 and chr10 (94.5 Mb) −log10 p 9.1; one whole-genome K from the same dosage gives λ_GC 0.65 and chr10 2.9. The high λ_GC under LOCO reflects long tracts (each QTL tagged by hundreds of windows) and polygenic traits; the threshold comes from permutations. Main README, Section 3.

**Model (step 26, `26_assoc_gridlmm.R`, from `scripts/Analyze_QTL_Founder2.R`):** GridLMM, ML, one chromosome at a time with its LOCO K. Every trait is scanned in several **scopes**:
- **ALL:** all 829 plots, taxon as a fixed effect (`ASSOC_FIXED_COL=TAXON`, the default). The family as the fixed effect (run with teosinte plants, 95 levels; called `F1FAMILY` then, now `TEOPLANT`; `F1FAMILY` is now the F1 plant) is kept as a check only: plots from the same family share most of their tracts, so a tract carried by a whole family is confounded with the family mean and absorbed, and the 94 extra parameters raise the permutation threshold. For DTS (829 plots) the peaks on chr7, chr8/9 and chr10 were similar either way, but the 5% threshold rose from 3.8 to 5.0 and the chr3 peak (4.4) fell below it. Family relatedness is already in K.
- **Per group** (`ASSOC_GROUP_COL`, default `TAXON`): Zd (155 plots), Zl (63), Zv (224), Zx (387), each on its own, with no fixed effect. Only windows with at least 10 carrier plots in that group are tested. `ASSOC_GROUP_COL=TEOPLANT` scans teosinte-plant families instead (`F1FAMILY`: F1 plants, smaller still), but only 12 of the 91 teosinte plants have at least 20 plots (largest 41), so power is low.
- **Additive:** y ~ taxon + (1|plot, K) + b·dosage; LRT for b (1 df). b = days per teosinte copy.
- **Dominance:** adds c·SEG (1 if the plot is SEG); LRT for c. Plot means: B73 = 0, DONOR = 2a, SEG = ¼·0 + ½(a + d) + ¼·2a = a + d/2, so **c = d/2**. c > 0: the teosinte allele is (partly) dominant; c < 0: (partly) recessive.
- **Taxon** is a fixed effect in ALL. (In the old script, "Family" = `sub("\\..*$", "", Line)` was already the taxon.)
- **Dominance** is tested only where the scope has at least 5 SEG and 5 DONOR plots; otherwise SEG and dosage carry the same information.
- **Threshold, per scope:** phenotypes are shuffled (within taxon for ALL, within the group otherwise), the scan rerun, and the genome-wide largest −log10 p kept; the 95th percentile over 1,000 permutations is that scope's 5% genome-wide threshold. About 1 min per permutation for all scopes on 2 cores: 100 array tasks × 10 permutations ≈ 20 min each. Neighbouring windows are nearly identical, so a Bonferroni over 21,309 windows (−log10 p = 5.63) is far too strict.

**First results (15 Nov 2026; threshold from only 25 permutations, −log10 p ≈ 3.8; rerun with 1,000):**

| Trait | Window (peak) | Plots with donor (SEG / DONOR) | Effect per teosinte copy | −log10 p | Dominance c, −log10 p |
|---|---|---|---|---|---|
| DTS | chr10: ~98.2 Mb | 76 (44 / 32) | **+0.99 days** | **8.2** | −0.25, 0.3 |
| DTS | chr9: ~1.0 Mb | 108 (62 / 46) | −0.73 days | 6.5 | +0.27, 0.4 |
| DTS | chr7: ~142.2 Mb | 95 (54 / 41) | −0.75 days | 6.0 | +0.13, 0.2 |
| DTS | chr3: ~202.6 Mb | 94 (51 / 43) | +0.62 days | 4.4 | −0.33, 0.5 |
| DTA | chr10: ~98.2 Mb | 76 (44 / 32) | **+0.97 days** | **8.9** | −0.34, 0.5 |
| DTA | chr9: ~4.4 Mb | 126 (76 / 50) | −0.57 days | 5.1 | +0.18, 0.3 |
| DTA | chr2: ~227.9 Mb | 109 (56 / 53) | +0.54 days | 4.6 | +0.25, 0.4 |
| DTA | chr8: ~128.8 Mb | 88 (59 / 29) | +0.65 days | 4.5 | −0.73, 1.7 |

- **chr10 is the strongest signal for both traits:** teosinte alleles delay flowering by about a day per copy. The support interval (windows within 1.5 −log10 p of the top) is about 89–105 Mb, a low-recombination region. ZmCCT10, the classic teosinte photoperiod gene (teosinte alleles delay flowering), is on chr10; step 27 checks whether it falls inside the interval.

**Per taxon** (best window per chromosome; no permutation thresholds yet):

| Trait | Taxon (plots) | Strongest windows: position, effect per copy, −log10 p |
|---|---|---|
| DTS | Zd (155) | chr10 ~11.8 Mb +1.7 d, 5.2 · chr3 ~223 Mb +1.4 d, 4.1 |
| DTS | Zl (63) | nothing above 2 (too few plots) |
| DTS | Zv (224) | chr10 ~92.2 Mb +1.5 d, 5.0 · chr3 ~226 Mb +1.2 d, 3.7 · chr7 ~154 Mb −1.0 d, 3.4 |
| DTS | Zx (387) | chr9 ~31.6 Mb −0.9 d, 5.0 · chr7 ~184 Mb +0.7 d, 4.2 · chr5 ~177 Mb +1.1 d, 3.9 |
| DTA | Zd (155) | chr10 ~40 Mb +1.7 d, 4.3 · chr3 ~224 Mb +1.3 d, 3.8 |
| DTA | Zl (63) | chr1 ~186 Mb +1.3 d, 2.9 |
| DTA | Zv (224) | **chr10 ~92.2 Mb +1.6 d, 6.7** · chr3 ~225 Mb +1.1 d, 4.1 |
| DTA | Zx (387) | chr5 ~14.7 Mb +0.8 d, 4.1 · chr6 ~121 Mb −0.8 d, 3.5 |

- The chr10 signal in the combined scan comes mainly from **Zv** (*parviglumis*); Zx shows no chr10 peak.
- chr3 ~223–226 Mb shows up in both Zd and Zv (teosinte later), and chr9 (teosinte earlier) in Zx and in the combined scan.
- Per-taxon scans have far fewer plots, so they find fewer and weaker peaks; Zl (63 plots) is too small.
- **No dominance signal:** the dominance scan peaks at −log10 p ≈ 4 (chr1), with no permutation threshold of its own yet.
- **Plots** (all plots; per-taxon plots are in `figures/assoc_spread/manhattan_<TRAIT>_<TAXON>_add.png`):

![DTS additive](figures/assoc_spread/manhattan_DTS_ALL_add.png)

![DTA additive](figures/assoc_spread/manhattan_DTA_ALL_add.png)

Dominance scans: `figures/assoc_spread/manhattan_DTS_ALL_dom.png`, `manhattan_DTA_ALL_dom.png`.

**Known genes on the plots.** `data/flowering_genes.tsv` lists genes by name and B73 v5 ID (zmcct10 = cct1, cct2, zcn8 = pebp8, zcn12 = pebp12, zmads69 = mads69; add rows freely). Step 25 looks up their positions in the GFF3 (`GENES_TSV`, `GFF_GLOB`) and writes `gene_positions.tsv`; step 26 marks each gene with a red star at the window that holds it and labels it, on every Manhattan plot (all plots and per taxon). Points are black and grey by chromosome; the dotted line is the scope's 5% permutation threshold; the title gives λ_GC.

**Other traits:** the scans are trait-agnostic. Step 28 (section 11) writes spatially corrected BLUEs for all traits of both years to `data/phenotypes/BZea_spats_BLUEs_combined.csv`, now the default `PHENO`; `TRAITS` in `config.sh` lists the traits scanned. With these phenotypes **1,286 plots** have a phenotype and k-mer calls (Zd 249, Zh 61, Zl 117, Zv 380, Zx 572), up from 829: the old flowering-time file covered only 906 lines. The first results above are from the old file.

**Peaks and genes (step 27, `27_assoc_genes.py`):** for each scope at its permutation threshold, significant windows are joined into peaks (gap < 5 Mb), each with a support interval (windows within 1.5 −log10 p of the top), and every B73 v5 gene in the interval is listed from the GFF3 (`GFF_GLOB`). `--find 'CCT'` also lists every CCT-domain gene (ZmCCT10 and relatives) with the best −log10 p within 5 Mb. Output: `${D21}/assoc_gridlmm/genes/`.

**Outputs** (`${D21}/assoc`, `${D21}/assoc_gridlmm`): `geno_dosage.csv`, `geno_seg.csv`, `window_map.tsv`, `pheno.csv` (with TAXON, F1FAMILY), `K_matrix_chr*.txt`; `scan_<TRAIT>.tsv` and `scan_<TRAIT>_<GROUP>.tsv` (per window: plots, carriers, SEG and DONOR plots, `beta_add`, `p_add`, `h2`, `c_dom`, `p_dom`), `perm_<TRAIT>_seed<N>.tsv`, `summary_<TRAIT>.tsv` (per scope: threshold, top window, windows above), `manhattan_<TRAIT>_<SCOPE>_{add,dom}.png`, `genes/`.

**On a laptop (no Slurm):** `bash final_script/run_assoc_local.sh DTS` (one or more traits; one terminal per trait runs them in parallel). It reads `tracts_all.tsv.gz` and `pool_summary.tsv` from `IN` (default `~/Documents/Research/data/BZea/introgression_spread`), builds the step-25 inputs once, then per trait: scan (~3 min, 1,284 plots, taxon fixed), `NPERM` permutations (default 100, ~1.5 min each), threshold, and `genes/regions_genes_<TRAIT>_ALL.tsv`: each significant region with every B73 v5 gene in it. Gene labels on the plots are off unless `MARK_GENES=1`.

**More permutations on a laptop:** `bash final_script/run_perm_local.sh DTS` adds permutations in chunks of 100 (one file per seed, `perm_<TRAIT>_seed<N>.tsv`) until `TOTAL` (1,000) is reached, keeping the ones already done, then reruns the summary (threshold, Manhattan plots) and step 27 (peaks, genes). `JOBS` chunks run at once with `CORES` each. One permutation takes ~1.5–2 min on 2 cores, so 900 more is ~5–8 h per trait with 4–6 chunks in parallel.

**Requirements:** R with GridLMM (`github.com/deruncie/GridLMM`), data.table, ggplot2.

---

## 11. Phenotypes: SpATS BLUEs, step 28

Two field trials at Clayton, NC: **2023** (CLY23_D4, 3 reps, 4,432 plots, 1,329 lines, planted 4 Apr 2023) and **2025** (CLY25_B5, 2 reps, 2,898 plots, 1,410 lines). 1,316 lines are in both. Raw files are in `data/phenotypes/raw/`: the two fieldbooks, the two field maps (plot numbers on a row × column grid; `B` = border, `X` = alley) and `name_change_final.txt` (Sequencing_ID → line name). B73 and the Purple check are in both trials and help fit the spatial trend; they are not in the outputs.

**Stage 1, per year and trait (`28_spats_blues.R`, SpATS):**
`y = Rep + Border + line (fixed) + f(column, row) + random row + random column + e`
- f is a 2-D P-spline surface (PSANOVA); segments = number of columns or rows / 3, between 8 and 20 (as in `scripts/Correction_spatial_Spats.R`).
- **Border** = 1 for plots next to a `B` cell (2023; the 2025 map has no border cells). Alleys stay as gaps in the coordinates.
- **Plots excluded** by their notes: NG, hybrid, wrong line, "B73?", afflicted, sickly (17 plots in 2023, 50 in 2025; `EXCLUDE_NOTES`).
- **Outliers** (continuous traits only): plots with |residual| > 3.5 robust SD are removed and the model refit once. Count and score traits (EN, Prolif, Kinki, NBR, LAE) get no outlier pass.
- **H²** (Oakey) from the same model with line random.
- Kinki and Prolif in 2023 were scored mostly in Rep 1 (1,382 of 1,612 plots); if Rep is then confounded with line, the model drops Rep (and Border if needed).
- **Binary traits** (ST, StPu, StPi) are not fitted: the value is the share of the line's plots scored 1.
- **DTS, DTA** = date − planting date. 2025's planting date is not in the fieldbook, so 2025 counts from 1 Jan (`PLANT_2025` fixes this). That shift is a constant, removed by the year effect below. **ASI** = DTS − DTA. **SPAD**: 2023 SPAD1 (mid July) is paired with 2025 SPAD; 2023 SPAD2 (early August) is its own trait.

**Stage 2, across years:** a weighted `lm(BLUE ~ line + year)` (weights 1/SE²) gives the year effect; the combined BLUE is the weighted mean of the year-adjusted BLUEs, on the 2023 scale. Lines seen in one year keep their adjusted BLUE.

**Results (H², and the correlation of line BLUEs between years):**

| Trait | What | H² 2023 | H² 2025 | r 2023–2025 |
|---|---|---|---|---|
| DTS | days to silking | 0.88 | 0.84 | 0.69 |
| DTA | days to anthesis | 0.89 | 0.82 | 0.68 |
| ASI | DTS − DTA | 0.61 | 0.57 | 0.43 |
| PH | plant height | 0.86 | 0.86 | 0.74 |
| EH | ear height | 0.78 | 0.74 | 0.63 |
| EN | ear number (nodes with ears) | 0.68 | 0.42 | 0.33 |
| Prolif | prolificacy (most ears on one node) | 0.61 | 0.55 | 0.21 |
| NBR | nodes with brace roots | 0.52 | 0.47 | 0.34 |
| SPAD | leaf greenness | 0.49 | 0.54 | 0.19 |
| BW, BL, SL | blade width, blade length, sheath length (2023 only) | 0.51, 0.56, 0.73 | | |
| Kinki, SPAD2 | 2023 only | 0.29, 0.40 | | |
| LAE | 2025 only | | 0.40 | |
| StPu, StPi | binary (line share) | | | 0.16, 0.09 |
| ST | binary, almost all 0 | | | |

- The 2023 flowering BLUEs match the earlier file (`BZea_FloweringTime_spats_BLUE_weighted.csv`, 906 lines): r = 0.97 for DTS and DTA. That file was 2023 only.
- Flowering and plant height repeat well across years. Prolif, SPAD, StPu and StPi do not (r < 0.25); Prolif may be scored on a different scale in the two years (2023: 1–4, 2025: 0–7).

**Outputs (`data/phenotypes/`):** `BZea_spats_BLUEs_{2023,2025,combined}.csv` (line name, traits, Sequencing_ID; one row per sequenced pool; step 25 reads these), `BZea_spats_BLUEs_long.tsv` (year, trait, line, BLUE, SE; checks included), `BZea_spats_summary.tsv`, `spats_plots/<year>_<trait>.pdf` (SpATS diagnostic plots), `spats_cache/` (one RDS per year × trait, not in git; a rerun skips cached traits, delete to refit).

**Requirements:** R with SpATS, dplyr, tidyr.

---

## 12. Joint multi-QTL model with per-taxon effects, step 29

Step 29 (`29_joint_qtl.R`) runs the QTL analysis in **R/qtl2** (Broman et al. 2019, CRAN). Every statistical step is an R/qtl2 function; the script only converts the k-mer calls into R/qtl2's format and collects the results. (An earlier hand-written version is in `old_scripts/29_joint_qtl_handwritten.R`.)

| What | R/qtl2 function |
|---|---|
| **Genotypes:** teosinte allele probability per 100-kb window = dosage / 2 (B73 0, SEG 0.5, DONOR 1), as allele probabilities with two alleles, B (B73) and T (teosinte). A SEG plot is ½ teosinte alleles on average. | (input object of class `calc_genoprob`) |
| **Kinship:** leave-one-chromosome-out | `calc_kinship(probs, "loco")` |
| **Additive scan:** taxon as covariate, LOCO kinship, 1 df | `scan1(probs, y, K, addcovar = taxon)` |
| **Per-taxon scan:** the QTL effect may differ by taxon | `scan1(..., intcovar = taxon)` |
| **Thresholds:** 5% genome-wide, permutations within taxon, for both scans | `scan1perm(..., perm_strata = taxon)` |
| **QTL and 1.5-LOD support intervals** (one per chromosome by default) | `find_peaks(threshold, drop = 1.5)` |
| **Do taxa differ?** LOD(per-taxon) − LOD(additive) at the QTL, df = taxa − 1 | (difference of the two scans) |
| **Joint model:** each QTL with taxon and all other QTL as covariates: conditional LOD, effect per teosinte copy ± SE | `fit1(..., addcovar = taxon + other QTL, contrasts = cbind(mu = c(1, 1), a = c(-1, 1)))` |
| **Per-taxon effects:** the same fit within each taxon (≥ 5 carrier plots) | `fit1` on that taxon's plots |

With `contrasts = cbind(mu = c(1, 1), a = c(-1, 1))`, the B73 allele mean is mu − a and the teosinte allele mean is mu + a, so **a is the effect of one teosinte copy** (dosage 0 → 2 changes the mean by 2a).

**Why taxon, not accession, for the per-QTL effects:** a typical window has ~90 carrier plots over 82 accessions, about one per accession, so accession effects cannot be estimated. Taxa have tens of carriers each.

**Run (cluster):**
```bash
Rscript -e 'install.packages(c("qtl2", "data.table"), repos = "https://cloud.r-project.org")'   # once
cd final_script; git pull; source config.sh
J=$(sbatch --parsable 25_assoc_inputs.sh)                            # inputs with the two-year BLUEs
N=$(wc -w <<< "$TRAITS"); sbatch --dependency=afterok:$J --array=1-$N 29_joint_qtl.sh
```
One array task per trait, 16 cores: ~5 min for the scans, 1–2 h for 2 × 1,000 permutations (one permutation ≈ 22 s on one core). Rerunning reuses the saved permutations. Laptop: `Rscript final_script/29_joint_qtl.R <IN>/assoc_spats DTS <IN>/qtl2`.

**Without permutations, on the k-mer scan's peaks (`29.2_joint_qtl_noperm.sh`):** `NPERM=0 PEAKS=<peaks_<TRAIT>_ALL.tsv>` takes the QTL from the k-mer GridLMM scan (step 27: top window and support interval of each region), so both analyses describe the **same QTL**. R/qtl2 still rescans the genome, and the QTL table puts its LOD / −log10 p next to GridLMM's at each peak, then adds the joint and per-taxon effects. ~5 min per trait. Copy the laptop peak files to `${D21}/assoc_gridlmm_spats/genes/` first. Output: `${D29}/noperm/`. Test (DTS): at the three k-mer peaks, GridLMM −log10 p 5.12 / 9.68 / 9.08 and R/qtl2 5.09 / 9.67 / 9.08: the two packages agree. Effects per teosinte copy: 0.77 / 1.00 / 1.02 days (GridLMM, one at a time) and 0.75 / 0.99 / 1.00 (R/qtl2 joint model).

**Conditional scans: more than one QTL in a region.** A step-27 region is a run of windows above the threshold (joined when < 5 Mb apart), so with long tracts one region can hold two QTL. After the scan's peaks are in, `29_joint_qtl.R` rescans the genome with taxon + all QTL so far as covariates (`scan1(..., addcovar = cbind(covar, QTL dosage/2))`), adds the best window above the genome-wide threshold, and repeats until none is left (`MAX_ADDED_QTL`, default 10). A window can be added only if it is significant in the ordinary scan (so no new regions) and has r² ≤ `MAX_R2_WITH_QTL` (0.5) with every QTL already in the model (so no collinear neighbours with opposite effects). Its support interval is the 1.5-LOD drop in the conditional scan (`lod_int`). The threshold is the step-26 GridLMM threshold, passed by 29.2 as `COND_MLOG10P` and converted to LOD (1 df). Outputs: `qtl2_<TRAIT>_added.tsv` (round, window, conditional LOD and −log10 p) and `qtl2_<TRAIT>_conditional.tsv` (the last conditional scan). Test on simulated data (600 plots, 3 chromosomes, true QTL at chr1 40 Mb, chr1 160 Mb and chr2 100 Mb; only the chr1 40 and chr2 100 Mb peaks given): one QTL added, chr1 160 Mb, conditional −log10 p 7.7; nothing else.

**Outputs** (`${D29}`):
- `qtl2_<TRAIT>_qtl.tsv`: one row per QTL: position, support interval, found by (additive or per-taxon scan), carriers, LOD, joint (conditional) LOD and −log10 p, effect per teosinte copy ± SE in the joint model, LOD and −log10 p for "taxa differ", PVE alone.
- `qtl2_<TRAIT>_by_taxon.tsv`: QTL × taxon: plots, carriers (SEG / DONOR), effect per copy ± SE, LOD.
- `qtl2_<TRAIT>_genes.tsv`: B73 v5 genes in each support interval.
- `qtl2_<TRAIT>_scan.tsv` (LOD per window, both scans), `qtl2_<TRAIT>_perm.tsv`, `qtl2_<TRAIT>_manhattan.png`.

**Test (DTS, two-year BLUEs, 1,284 plots; thresholds from only 4 permutations, so rough):** QTL on chr1 ~85.9 Mb (+0.74 d per teosinte copy in the joint model), chr5 ~221.8 Mb (+0.98), chr7 ~142 Mb (−0.61), chr9 ~11 Mb (−0.56) and chr10 ~94.8 Mb (+0.99; ZmCCT10 region). Taxa differ strongly at chr1 (Zl +3.3 d, others ≈ 0–0.9) and chr5 (Zl +3.8, Zd +1.7, Zv/Zx +0.5); chr7, chr9 and chr10 act alike across taxa (chr10: Zd 1.2, Zv 0.9, Zx 0.9). The earlier hand-written version gave the same QTL and effects.

The step-26 GridLMM scan and the R/qtl2 additive scan are the same model (taxon fixed, LOCO kinship, additive dosage) in two packages, so they check each other. R/qtl2 runs on the cluster; GridLMM runs on the laptop.

**References:** Broman KW, Gatti DM, Simecek P, et al. (2019) R/qtl2: software for mapping quantitative trait loci with high-dimensional data and multiparent populations. *Genetics* 211:495–502. Chen Q, et al. (2019) TeoNAM. *Genetics* 213:1065–1078.

---

## 13. Genes and GO terms in the QTL regions, step 30

`30_genes_go.R` joins every gene in the significant regions (step 27, `regions_genes_<TRAIT>_ALL.tsv`, or `peak_genes_<TRAIT>_ALL.tsv`) to a GO annotation table (`GeneID GeneName Family_Subfamily ProteinClass GO_MF GO_BP GO_CC`) with `dplyr::left_join`, and flags genes whose name, family or GO terms match keywords for the trait: flowering time (DTS, DTA, ASI), height (PH, EH), or branching and inflorescence (EN, Prolif, NBR, SL, BL, BW). The keyword lists are at the top of the script. Flagging is a filter for reading, not evidence.

```bash
Rscript final_script/30_genes_go.R <IN>/assoc_gridlmm_spats/genes <IN>/GO/GO_terms_all_candidates.txt <IN>/GO
```
Each gene also gets the −log10 p and effect of the 100-kb window it lies in, from the step-26 scan (`scan_<TRAIT>.tsv`, read from the folder above the genes folder, or a 4th argument), and the tables are sorted by that p-value, so the genes under the highest peaks come first. All genes in one window share its p-value: the scan cannot tell them apart. Outputs: `genes_GO_all.tsv` (every trait × gene) and `genes_GO_all_<TRAIT>.tsv` (one file per trait), `genes_GO_flagged.tsv`, `genes_GO_flagged_<TRAIT>.tsv`. Needs dplyr, readr, stringr, purrr.

---

## 14. Figures: k-mer scan and joint QTL side by side, step 31

`31_joint_qtl_figures.R` draws, per trait: **(A)** the k-mer additive scan (step 26; −log10 p per window, dotted line = 5% permutation threshold when the step-26 summary has one, QTL numbered at their top windows) and **(B)** the joint QTL model at the same QTL (step 29.2): effect per teosinte copy with 95% CI in the joint model (black) and within each taxon (colours), with the −log10 p of the joint test and of "taxa differ" on the right.

```bash
Rscript final_script/31_joint_qtl_figures.R <IN>/assoc_gridlmm_spats <IN>/joint_qtl/noperm <IN>/joint_qtl/noperm/figures
```
Outputs: `joint_qtl_<TRAIT>.png` and `joint_qtl_all_traits.pdf`. Needs ggplot2, patchwork, data.table. Example (test run, DTS): `figures/joint_qtl_example/joint_qtl_DTS_test.png`.

---

## 15. Population structure from k-mers (sourmash), step 32

The ancestry dosage cannot separate the taxa (it says teosinte or not, not which teosinte; taxon explains ≤ 2.5% of each of its first 10 PCs). Step 32 uses the non-B73 k-mers instead, with **sourmash** (FracMinHash sketches, k = 31, scaled = `SOURMASH_SCALED` = 1,000):
- `32a_sourmash_sketch.sh` (array): task 1 = B73, tasks 2–9 = the 8 assemblies in `DONOR_ASSEMBLIES`, tasks 10+ = pools (10 per task) from the trimmed reads. Skips done sketches.
- `32b_kmer_taxon_profile.py` (via `32b_kmer_taxon_profile.sh`): non-B73 hashes per assembly, taxon-specific sets (taxon union minus the other taxa), and per pool: f per taxon, f_teo (all teosinte k-mers), containment per assembly, k-mer taxon (largest f) and agreement with the pedigree taxon.
- `32c_kmer_pca.R` (run by the same job): centred log-ratio of each pool's f shares, `prcomp`, PC1–2 and PC3–4 coloured by pedigree taxon; stacked taxon shares per pool; agreement table.

```bash
pip install sourmash        # once, in the env used for the jobs
N=$(awk -F'\t' 'NR>1 && ($2=="control"||$2=="donor")' ${D11}/pools.tsv | wc -l)
J=$(sbatch --parsable --array=1-$(( 9 + (N + 9) / 10 ))%60 32a_sourmash_sketch.sh)
sbatch --dependency=afterok:$J 32b_kmer_taxon_profile.sh
```
Simulation test (5 taxa × 6 pools, 10% donor, 1× reads, scaled = 20): 30 / 30 pools assigned to their taxon, all five taxa separated on PC1–PC4. Output: `${D32}/kmer_taxon_profile.tsv`, `${D32}/pca/`.

---

## 15b. Fine-mapping inside the QTL support intervals (SuSiE), step 33

`33_susie_finemap.R <step-25 dir> <TRAIT> <qtl2_<TRAIT>_qtl.tsv> <out dir> [qtl_genes/<TRAIT>_qtl_genes.tsv]`

For each QTL of the joint model (step 29), the windows of its support interval are fitted together with `susieR::susie`:
y = taxon + the trait's other QTL (top windows) + polygenic (LOCO kinship) + interval windows + e. The polygenic h2 is
estimated by REML without the interval (eigen-decomposition of K, 1-D search); y, windows and covariates are multiplied by
V^(-1/2) (V = h2 K + (1 − h2) I) and the covariates projected out; then `susie(X, y, L = 10)`.
Outputs per trait: `susie_<TRAIT>_qtl.tsv` (interval, genes, credible-set width and genes, top windows = fewest windows with
half of the probability, best window PIP), `susie_<TRAIT>_cs.tsv` (one row per 95% credible set), `susie_<TRAIT>_pip.tsv`
(PIP per window), `susie_<TRAIT>_genes.tsv` (PIP per gene). Options: PAD_MB (0), SUSIE_L (10), COVERAGE (0.95),
MIN_ABS_CORR (0.5). About 15 s per trait on a laptop; needs `susieR` and `data.table`.

`33b_pip_to_gene_tables.py --susie <out dir> --genes qtl_genes` adds `window_pip`, `in_credible_set` and `in_top_windows`
to the gene tables (run again after the gene tables are rebuilt).

Windows inside the same tract in every pool have identical dosage and share the probability, so the resolution is set by
where tracts end inside the interval. Results and interpretation: main README, section 3.4.3.

## 15c. Validation with targeted sequencing of 96 plots (MolBreeding panel), steps 34–34c

96 of our plots were also genotyped by targeted sequencing at high depth (`/rsstu/users/r/rrellan/BZea/targseq/data`,
paired-end FASTQ named e.g. `Zd0010_P3_P3_P3211` = plot `Zd.0010_P3_P3_P3.2.1.1`; all 96 match a plot, 90 have k-mer calls).
- `34_targseq_align.sh` (array, one task per sample): fastp, bwa mem to B73 v5, sorted BAM. No duplicate removal.
- `34b_targseq_call.sh` (array 1–10, one task per chromosome): bcftools mpileup with allele depths + multi-sample call,
  biallelic SNPs with QUAL >= 30.
- `34c_targseq_compare.py`: donor allele fraction (AF) per sample and site against our call at that place. No donor genotype
  is needed. Sites are filtered without using our calls (depth >= 10 in >= 20 samples; dropped if alt in more than half
  of the samples: paralogs or differences between our B73 and the v5 reference). Outputs: AF classes by our call, per-sample
  summary (donor alleles inside our B73 windows = missed introgressions; AF in SEG and DONOR windows), 1-Mb bin concordance
  (our call vs the targseq call), AF histograms. Expected AF: B73 0; DONOR 1 where the donor differs from B73; SEG about
  0.5 if the targseq DNA is the same pool, 0 / 0.5 / 1 if it is one plant of the plot.
Tested on simulated data (10 samples, two chromosomes): the expected classes and 100% bin concordance are recovered.
- `34d_targseq_tracts.py`: the same check per tract of ours, assuming the targseq DNA is one plant of the plot. A site counts
  as donor evidence only with >= 3 alt reads and AF >= 0.2. Plant genotype per tract (AA / AB / BB / unclear) against our call
  (B73 -> AA, DONOR -> BB, SEG -> AA : AB : BB = 1 : 2 : 1 under Mendel), and 2-Mb windows inside our B73 regions with more
  donor evidence than the sample's own noise allows (hidden introgressions). Tested on simulated single plants at our real tracts.

## 16. Mexicana races as sub-taxa (SUBTAXON)

*Mexicana* (Zx, 570 plots) comes from four races that differ in origin and adaptation: **Chalco** (14 accessions, 115 plots; highland, median 2,388 m), **Mesa Central** (16, 165), **Durango** (3, 146) and **Nobogame** (2, 142); `data/metadata_BZea.csv` (`taxa_code`). *Parviglumis* is all Balsas. Step 25 with `--metadata` adds `SUBTAXON` (Zd, Zh, Zl, Zv, Zx_Chal, Zx_Dura, Zx_Mesa, Zx_Nobo) and `ELEVATION` to `pheno.csv`.

- **Scan:** `FIXED_COL=SUBTAXON` (8 groups instead of 5; permutations then shuffle within SUBTAXON). Laptop: `FIXED_COL=SUBTAXON bash final_script/run_assoc_local.sh DTS`; inputs and results go to `assoc_spats_subtaxon/` and `assoc_gridlmm_spats_subtaxon/`, so the taxon run is untouched. More permutations: `FIXED_COL=SUBTAXON bash final_script/run_perm_local.sh DTS`.
- **Joint QTL model:** `TAXON_COL=SUBTAXON` gives one effect per race at each QTL. Cluster: copy the SUBTAXON peaks to `${D21}/assoc_gridlmm_spats_subtaxon/genes/`, then `sbatch --export=ALL,TAXON_COL=SUBTAXON --array=1-$N 29.2_joint_qtl_noperm.sh` (output `${D29}/noperm_subtaxon`).

Test (DTS, no permutations): the scan peaks barely move (chr5 221.8 Mb −log10 p 9.46 vs 9.68 with taxon; chr10 9.22 vs 9.08; chr1, chr9 and chr5 206 Mb the same), so race differences in mean flowering do not drive the peaks. The joint model then splits the *mexicana* effects: at chr5 221.8 Mb the effect is in **Chalco** (+1.1 d, 8 carrier plots), ~0 in the other races; at chr10 94.5 Mb all races delay flowering (+0.6 to +1.1 d).

---

## 17. Running everything on the cluster

GridLMM (step 26) and R/qtl2 (step 29) in one conda env:
```bash
conda create -p /usr/local/usrapps/maize/ntanduk/bzea_gwas -c conda-forge r-base=4.3 r-data.table r-remotes r-rcpp r-rcppeigen r-rcppparallel \
  r-matrix r-lme4 r-glmnet r-doparallel r-foreach r-iterators r-itertools r-ggplot2 r-patchwork r-qtl2 \
  python=3.11 numpy pandas compilers make -y
conda activate /usr/local/usrapps/maize/ntanduk/bzea_gwas
Rscript -e 'remotes::install_github("deruncie/GridLMM", upgrade = "never")'
Rscript -e 'library(GridLMM); library(qtl2); library(data.table); cat("OK\n")'
```
Then, from `final_script/` with the env active: `bash submit_assoc_all.sh`. It submits step 25, and for the fixed effect TAXON and SUBTAXON (each in its own folder, `${D21}/assoc_gridlmm_spats` and `..._subtaxon`): the scan, 1,000 permutations (100 tasks × 10), `26_assoc_finish.sh` (threshold, Manhattan plots, peaks, genes) and the joint QTL model on those peaks (`${D29}/noperm`, `noperm_subtaxon`). `FIXEDS="TAXON" bash submit_assoc_all.sh` runs one only.
