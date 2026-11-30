#!/usr/bin/env Rscript
## kintroQTL from the command line, for cluster jobs (one trait or one permutation chunk per job).
## Find this file with:  Rscript -e 'cat(system.file("scripts", "kintroQTL.R", package = "kintroQTL"))'
##
##   Rscript kintroQTL.R inputs <tracts_all.tsv.gz> <pool_summary.tsv> <pheno.csv> <in_dir>
##   Rscript kintroQTL.R scan   <in_dir> <TRAIT> <out_dir> [cores]
##   Rscript kintroQTL.R perm   <in_dir> <TRAIT> <out_dir> <n_perm> <seed> [cores]
##   Rscript kintroQTL.R qtl    <in_dir> <TRAIT> <out_dir> [gff3]
##
## inputs: kq_read + kq_write (dose, SEG, window map, phenotypes, LOCO kinship).
## scan:   kq_scan -> scan_<TRAIT>.tsv (and one file per group with GROUP set).
## perm:   kq_perm -> perm_<TRAIT>_seed<seed>.tsv; run several seeds as separate jobs.
## qtl:    all perm_<TRAIT>_seed*.tsv -> threshold, summary_<TRAIT>.tsv, peaks_<TRAIT>.tsv, joint model
##         (qtl_<TRAIT>.tsv, qtl_by_taxon_<TRAIT>.tsv, qtl_added_<TRAIT>.tsv), genes_<TRAIT>.tsv with a GFF3,
##         manhattan_<TRAIT>.png.
## Environment (optional): SAMPLE_COL (Sequencing_ID), MIN_CARRIERS (20), FIXED (TAXON; "none" for no fixed
##   effect), STRATA (= FIXED), GROUP (unset: ALL only; e.g. TAXON adds one scan per taxon), DOMINANCE (1),
##   ALPHA (0.05), GAP (5e6), DROP (1.5)
suppressPackageStartupMessages({ library(kintroQTL); library(data.table) })
a <- commandArgs(TRUE); mode <- a[1]
env <- function(k, d) { v <- Sys.getenv(k, ""); if (v == "") d else v }
nul <- function(v) if (is.null(v) || v %in% c("", "none")) NULL else v
FIXED <- nul(env("FIXED", "TAXON")); STRATA <- nul(env("STRATA", if (is.null(FIXED)) "none" else FIXED)); GROUP <- nul(env("GROUP", ""))
w <- function(d, f) if (!is.null(d) && nrow(d)) fwrite(d, f, sep = "\t")

if (mode == "inputs") {
  x <- kq_read(a[2], a[3], a[4], env("SAMPLE_COL", "Sequencing_ID"), min_carriers = as.integer(env("MIN_CARRIERS", "20")))
  kq_write(x, a[5]); print(x)
} else {
  x <- kq_load(a[2]); trait <- a[3]; out <- a[4]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
  if (mode == "scan") {
    s <- kq_scan(x, trait, FIXED, GROUP, dominance = env("DOMINANCE", "1") == "1", cores = as.integer(if (length(a) >= 5) a[5] else 1))
    for (sc in names(s)) w(s[[sc]], file.path(out, if (sc == "ALL") sprintf("scan_%s.tsv", trait) else
      sprintf("scan_%s_%s.tsv", trait, gsub("[^A-Za-z0-9._-]", "_", sc))))
  } else if (mode == "perm") {
    pm <- kq_perm(x, trait, as.integer(a[5]), as.integer(a[6]), FIXED, STRATA, GROUP, cores = as.integer(if (length(a) >= 7) a[7] else 1))
    w(pm, file.path(out, sprintf("perm_%s_seed%s.tsv", trait, a[6])))
  } else if (mode == "qtl") {
    s <- list(ALL = fread(file.path(out, sprintf("scan_%s.tsv", trait)), data.table = FALSE))
    pf <- list.files(out, sprintf("^perm_%s_seed.*\\.tsv$", trait), full.names = TRUE)
    if (!length(pf)) stop("no perm_", trait, "_seed*.tsv in ", out)
    pm <- as.data.frame(rbindlist(lapply(pf, fread)))
    alpha <- as.numeric(env("ALPHA", "0.05")); thr <- kq_threshold(pm, "ALL", alpha)
    sm <- kq_summary(s, pm, trait, alpha); w(sm, file.path(out, sprintf("summary_%s.tsv", trait))); print(sm)
    pk <- kq_peaks(s$ALL, thr, as.numeric(env("GAP", "5e6")), as.numeric(env("DROP", "1.5")))
    w(pk, file.path(out, sprintf("peaks_%s.tsv", trait)))
    if (nrow(pk)) {
      j <- kq_joint(x, trait, pk, thr, s$ALL, if (is.null(FIXED)) "TAXON" else FIXED, as.numeric(env("DROP", "1.5")))
      w(j$qtl, file.path(out, sprintf("qtl_%s.tsv", trait))); w(j$by_taxon, file.path(out, sprintf("qtl_by_taxon_%s.tsv", trait)))
      w(j$added, file.path(out, sprintf("qtl_added_%s.tsv", trait))); w(j$scan, file.path(out, sprintf("qtl2_scan_%s.tsv", trait)))
      if (length(a) >= 5) w(kq_genes(data.frame(id = j$qtl$qtl, chr = j$qtl$chr, start = j$qtl$interval_start_Mb * 1e6,
                                                end = j$qtl$interval_end_Mb * 1e6), a[5]), file.path(out, sprintf("genes_%s.tsv", trait)))
      print(j$qtl[, c("qtl", "interval_start_Mb", "interval_end_Mb", "found_by", "lod_joint", "effect_per_copy_joint", "se")], row.names = FALSE)
    } else message("no peaks above the threshold")
    if (requireNamespace("ggplot2", quietly = TRUE))
      ggplot2::ggsave(file.path(out, sprintf("manhattan_%s.png", trait)), kq_manhattan(s$ALL, thr, title = trait),
                      width = 11, height = 4.2, dpi = 200, bg = "white")
  } else stop("mode must be inputs, scan, perm or qtl")
}
