# kintroQTL

**QTL mapping on k-mer introgression calls.**

kintroQTL maps QTL in backcross-derived introgression populations from the window calls of [kintro](../kintro) (B73 / SEG / DONOR per 100-kb window and line). It turns the calls into genotypes, scans the genome with a linear mixed model, sets genome-wide thresholds by permutation, and fits all QTL together with an effect for each donor taxon.

It is the association workflow of the BZea project (maize B73 × five teosinte taxa, BC2S3) as an R package. The statistics are not new. The scan uses [GridLMM](https://github.com/deruncie/GridLMM) (Runcie & Crawford 2019), and the joint model uses [R/qtl2](https://kbroman.org/qtl2/) (Broman et al. 2019). What kintroQTL adds is the step from pooled, low-coverage k-mer ancestry calls to inputs for these tools, and the steps between them.

Status: version 0.1, in development. BZea results with this workflow: [BZea_genotyping README](../README.md), Section 3.

## How it works

| Step | Function | What it does |
|---|---|---|
| 1. Genotypes | `kq_read` | Per line and window: **dose** = expected donor alleles per plant (B73 0, SEG 1, DONOR 2; a SEG pool holds ¼ AA, ½ AB, ¼ BB plants) and a SEG indicator. Lines are kept if their pool is a donor pool that kintro flagged "ok". Windows are kept if at least `min_carriers` lines carry donor there. |
| 2. Kinship | `kq_read` | For each chromosome, a **leave-one-chromosome-out (LOCO)** kinship from the centred dose of every varying window on the other chromosomes, so a QTL is not tested against a kinship that already contains it. |
| 3. Scan | `kq_scan` | Per window, `y ~ taxon + (1 | line) + b·dose`, fitted by maximum likelihood with GridLMM, 1-df likelihood-ratio test; **b = effect per donor copy**. Optional dominance test, `+ c·SEG` against the additive model (c > 0: donor allele partly dominant, c < 0: partly recessive). Optional separate scans within each taxon. |
| 4. Threshold | `kq_perm`, `kq_threshold` | The trait is shuffled **within taxon**, the genome is rescanned, and the genome-wide maximum −log10 p is kept. The threshold is the 95th percentile. Split permutations over cluster jobs with different seeds. |
| 5. Peaks | `kq_peaks` | Windows above the threshold, joined into a region when less than 5 Mb apart. Each region's top window gets a support interval (the windows within 1.5 −log10 p units of it). |
| 6. Joint model | `kq_joint` | With R/qtl2, at each peak: effect per donor copy with the taxon and **all other QTL** as covariates (conditional LOD, SE), variance explained alone, a test of whether taxa differ (per-taxon effects, `intcovar`), and the effect within each taxon. Optional conditional scans (forward selection) look for a second QTL inside a long significant region. |
| | `kq_genes` | Genes of a GFF3 inside the support intervals. |
| | `kq_run` | Steps 1–6 for several traits, with files and Manhattan plots. |
| | `kq_simulate` | Simulated lines with known QTL, in kintro's format. |

## Install

GridLMM is not on CRAN, so install it first:

```r
install.packages(c("remotes", "qtl2", "data.table", "ggplot2"))
remotes::install_github("deruncie/GridLMM")
remotes::install_github("nirwan1265/BZea_genotyping", subdir = "kintroQTL")
```

## Try it

```r
library(kintroQTL)
sim <- kq_simulate("kq_demo/data")          # 320 lines in 40 families, 2 taxa, QTL on chr1 and chr2
res <- kq_run("kq_demo/data/tracts_all.tsv.gz", "kq_demo/data/pool_summary.tsv", "kq_demo/data/pheno.csv",
              traits = c("TRAIT1", "TRAIT2"), out_dir = "kq_demo/results", n_perm = 100)
res$TRAIT1$joint$qtl                         # compare with sim$qtl; TRAIT2 has no QTL
```

This takes about 5 minutes. It finds both simulated QTL (chr1 at 20 Mb with +0.9 per copy, chr2 at 40 Mb with −0.7 per copy). The intervals are 18.5–21.6 and 38.6–41.7 Mb, and the joint effects are +0.61 ± 0.11 and −0.89 ± 0.16. TRAIT2, which has no QTL, gives no peak.

## Inputs

```
tracts_all.tsv.gz   kintro: SAMPLE GROUP CHROM START END STATE   (STATE = B73, SEG or DONOR)
pool_summary.tsv    kintro: SAMPLE ROLE GROUP ... FLAG          (GROUP = donor taxon; FLAG ok or NOISY)
pheno.csv           column 1 = line ID, trait columns, and the line's kintro SAMPLE (default column Sequencing_ID)
```

Use field-corrected trait values (e.g. BLUEs). The taxon is the kintro GROUP and is used as fixed effect and permutation stratum. To use a finer grouping (e.g. races of one taxon), add a column to `x$pheno` and pass it as `fixed`.

## Step by step

```r
x  <- kq_read("tracts_all.tsv.gz", "pool_summary.tsv", "pheno.csv")
s  <- kq_scan(x, "DTA", group = "TAXON", cores = 4)       # s$ALL, plus one scan per taxon
pm <- kq_perm(x, "DTA", n_perm = 1000, seed = 1, cores = 4)
thr <- kq_threshold(pm)                                     # 5% genome-wide, -log10 p
pk <- kq_peaks(s$ALL, thr)
j  <- kq_joint(x, "DTA", pk, threshold = thr, scan = s$ALL)
j$qtl; j$by_taxon
kq_manhattan(s$ALL, thr, title = "DTA")
```

## On a cluster

`inst/scripts/kintroQTL.R` runs each step from the command line, so traits and permutation chunks can be separate jobs:

```bash
S=$(Rscript -e 'cat(system.file("scripts", "kintroQTL.R", package = "kintroQTL"))')
Rscript $S inputs tracts_all.tsv.gz pool_summary.tsv pheno.csv qtl_inputs
Rscript $S scan qtl_inputs DTA qtl_out 4
for seed in $(seq 1 10); do Rscript $S perm qtl_inputs DTA qtl_out 100 $seed 4; done   # e.g. a Slurm array
Rscript $S qtl qtl_inputs DTA qtl_out genes.gff3           # threshold, peaks, joint model, genes, plot
```

Options are set with environment variables (`FIXED`, `STRATA`, `GROUP`, `DOMINANCE`, `MIN_CARRIERS`, `ALPHA`, `GAP`, `DROP`; see the top of the script).

## Output

- **`scan_<T>.tsv`:** per window: −log10 p and effect per donor copy (additive), dominance p and c, heritability, and carrier counts.
- **`summary_<T>.tsv`:** threshold, top window, number of windows above the threshold, λ_GC.
- **`peaks_<T>.tsv`:** regions, top windows and support intervals.
- **`qtl_<T>.tsv`:** one row per QTL: interval, GridLMM −log10 p and effect, R/qtl2 LOD alone and jointly, joint effect ± SE, the taxa-differ test, variance explained.
- **`qtl_by_taxon_<T>.tsv`:** QTL × taxon: carriers, effect per copy ± SE.
- **`qtl_added_<T>.tsv`:** QTL added by the conditional scans.
- **`genes_<T>.tsv`:** genes in the intervals.
- **`manhattan_<T>.png`:** Manhattan plot.

## Tests

- **Unit tests:** `testthat` checks the genotype coding against the simulated tracts, the write/load round trip, that the simulated QTL are found with the right sign, and that a trait without QTL gives no peak.
- **Same results as the BZea scripts.** On the same simulated data, kintroQTL gives the same results as `final_script/25_assoc_inputs.py`, `26_assoc_gridlmm.R` (scan, permutations), `27_assoc_genes.py` (peaks) and `29_joint_qtl.R` (joint model):
  - genotypes: identical;
  - −log10 p: within 1e-5 (the scripts round the kinship to 6 decimals in their files);
  - peaks: identical;
  - joint and per-taxon effects: identical.

## References

- **GridLMM:** Runcie DE, Crawford L (2019) Fast and flexible linear mixed models for genome-wide genetics. *PLoS Genetics* 15: e1007978. [doi:10.1371/journal.pgen.1007978](https://doi.org/10.1371/journal.pgen.1007978)
- **R/qtl2:** Broman KW, Gatti DM, Simecek P, et al. (2019) R/qtl2: software for mapping quantitative trait loci with high-dimensional data and multiparent populations. *Genetics* 211: 495–502. [doi:10.1534/genetics.118.301595](https://doi.org/10.1534/genetics.118.301595)

## License

Apache 2.0 (see `LICENSE`).
