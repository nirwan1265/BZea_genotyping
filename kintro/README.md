# kintro

**Alignment-free introgression calling in pooled, low-coverage sequencing.**

kintro calls, for every 100-kb window of a pooled sample, whether the plants in the pool are all homozygous for the recurrent parent (**B73**), all homozygous for the donor (**DONOR**), or a segregating mix (**SEG**). It was written for the BZea population (B73 × five teosinte taxa, BC2S3, pools of 6 plants sequenced at about 0.8×), where SNP calling from mapped reads is unreliable. It works on any backcross-derived pools with a reference genome for the recurrent parent and assemblies of the donor taxa.

Status: version 0.1, in development. The model and its results on 1,266 BZea donor pools are described in the [BZea_genotyping README](../README.md) (sections 2.4–2.9).

## How it works

1. **Count k-mers, no mapping.** For each window, count how many of the reference's single-copy 31-mers a sample's reads contain (KMC + KCFtools; `scripts/`).
2. **Score the window.** r = the pool's count ÷ what recurrent-parent control samples at the same depth find. B73 gives r ≈ 1, DONOR r ≈ d (the share of the window's k-mers the donor keeps), SEG falls in between.
3. **Model the pool.** The SEG emission averages over the possible donor fractions of a pool of n plants (k donor copies, k ~ Binomial(2n, ½)), with the detection curve at the pool's own coverage. A per-pool scale and an outlier term absorb pool-level differences.
4. **HMM along the genetic map.** Switches cost more where recombination is rare; the switch rate ρ is chosen by likelihood over all pools.
5. **Donor levels from your own pools.** The donor plants are rarely the assembly plants, so each window's DONOR level is learned from all pools of the taxon at once (`kintro levels`), and its uncertainty (τ) from the disagreement between assemblies.
6. **Informative k-mers where contrast is low.** Where the donor keeps most of the reference's k-mers, SEG and DONOR score almost the same. There kintro counts only the taxon's *informative* k-mers (in none of its assemblies), window by window, when they raise the contrast (`kintro choose`).

On BZea, targeted sequencing of 83 plots agrees with the calls where it can classify a tract (≥ 1 Mb; three bad samples left out): 96.6% of B73, 95.2% of DONOR and 85.8% of SEG tracts.

## Install

```bash
pip install "git+https://github.com/nirwan1265/BZea_genotyping.git#subdirectory=kintro"
# or, from a clone:  pip install -e kintro        (add [plots] for block figures, [test] for pytest)
kintro --version
```

Python ≥ 3.9, numpy, scipy. Counting k-mers needs [KMC 3](https://github.com/refresh-bio/KMC) and [KCFtools](https://github.com/sivasubramanics/kcftools) (only for the scripts in `scripts/`).

## Try it

```bash
kintro demo --out kintro_demo --jobs 4
```

This simulates 48 pools of two donor taxa (one with a single assembly; donors that differ from the assemblies; low-contrast stretches) plus 10 controls, runs the whole workflow (about 20 s) and reports how many windows are called right after each pass.

## Inputs

```
pools.tsv                             SAMPLE  ROLE (donor | control)  GROUP (donor taxon)
windows/<SAMPLE>.tsv.gz               per-window counts of the reference's single-copy k-mers (seqname, start, observed_kmers)
reference/B73.tsv.gz                  the reference's own count per window (the denominator)
reference/<ASSEMBLY>.tsv.gz           each donor assembly's count of the reference's k-mers
maps/<chr>.map                        genetic map per chromosome (bp ... cM)
informative/sets/B73_inf_<TAXON>.tsv.gz        optional: the reference's count of the taxon's informative k-mers
informative/windows/<TAXON>/<SAMPLE>.tsv.gz    optional: each sample's count of them (controls: every taxon)
```

At least 3 controls (recurrent-parent samples sequenced like the pools) are needed; 10 were used for BZea. Making the counts:

```bash
bash scripts/kmer_sets.sh reference B73.fa sets 16 chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10
bash scripts/count_windows.sh sets/ref_uniq sets/ref_windows.fa B73 reference/B73.tsv.gz 8 set
bash scripts/count_windows.sh sets/ref_uniq sets/ref_windows.fa Gigi reference/Gigi.tsv.gz 8 fasta Zd-Gigi.fa
bash scripts/count_windows.sh sets/ref_uniq sets/ref_windows.fa POOL1 windows/POOL1.tsv.gz 8 reads POOL1_R1.fq.gz POOL1_R2.fq.gz
# informative k-mers (optional)
bash scripts/kmer_sets.sh informative sets Zd 16 Zd-Gigi.fa Zd-Momo.fa
bash scripts/count_windows.sh sets/inf_Zd sets/ref_windows.fa B73 informative/sets/B73_inf_Zd.tsv.gz 8 set
bash scripts/count_windows.sh sets/inf_Zd sets/ref_windows.fa POOL1 informative/windows/Zd/POOL1.tsv.gz 8 reads POOL1_R1.fq.gz POOL1_R2.fq.gz
```

## Run

All at once (three passes: assembly levels → learned levels → informative k-mers):

```bash
kintro run --pools pools.tsv --windows windows --reference reference --assemblies Gigi:Zd,Momo:Zd,TIL11:Zv \
  --maps maps --informative-windows informative/windows --informative-reference informative/sets --out results --jobs 8
```

Or step by step, e.g. one pool per job on a cluster (`kintro call --samples POOL1 ...`):

| Command | What it does | Output |
|---|---|---|
| `kintro call` | scores windows and runs the HMM over the ρ and scale grids | `<SAMPLE>.npz` per sample |
| `kintro collect` | picks ρ over all pools, writes the calls | `tracts_all.tsv.gz`, `pool_summary.tsv`, `rho_loglik.tsv` |
| `kintro levels` | learns each window's DONOR level from all pools of a taxon | `<TAXON>.npy` (→ `call --levels`) |
| `kintro choose` | picks the windows that switch to a taxon's informative k-mers | `<TAXON>.npz` (→ `call --informative`) |
| `kintro simulate`, `kintro demo` | simulated data with the true states | |

`kintro <command> -h` lists every option; the defaults are the BZea settings (6 plants per pool averaged over 3–6, prior 84.4 / 6.25 / 9.4%, ρ grid 0.25–8, scale grid 0.5–1.8, τ on).

## Output

`results/calls/tracts_all.tsv.gz`: `SAMPLE GROUP CHROM START END STATE` (B73, SEG or DONOR). `pool_summary.tsv`: per pool the noise σ (NOISY if > 0.15), the fitted scale, the share of the genome in each state and the donor share (DONOR + SEG/2). With `--plots`, one page per pool in `blocks_<GROUP>.pdf`.

## Tests

`pytest kintro/tests` checks the forward-backward against brute-force enumeration, the emissions, the decoding, and the whole workflow on a simulated data set. The package gives the same calls as the BZea pipeline scripts (`final_script/20_kmer_hmm.py`, `new_model/fix1/fx1_kmer_hmm.py`, `21_kmer_collect.py`, `20c_pool_levels.py`, `fx1_3_choose.py`) on the same inputs, about five times faster (the HMM runs all ρ and scale values at once).

## License

Apache 2.0 (see `LICENSE`).
