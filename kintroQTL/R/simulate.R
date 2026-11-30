## Simulated introgression lines with known QTL, in kintro's output format.

#' Simulate kintro calls and phenotypes with known QTL
#'
#' Families of lines carry donor segments (SEG or DONOR) on a recurrent-parent background; lines of a family
#' share their family's segments, so lines are related. \code{TRAIT1} = taxon effect + QTL effects per donor copy
#' + family effect + noise; \code{TRAIT2} has no QTL. Also adds control pools, NOISY pools and phenotyped lines
#' without calls, which \code{kq_read} must leave out.
#' @param out_dir if given, writes tracts_all.tsv.gz, pool_summary.tsv, pheno.csv and truth_qtl.tsv there.
#' @param n_families,lines_per_family families and lines per family.
#' @param taxa donor taxa (families are spread over them).
#' @param n_chr,chr_len,window chromosomes, their length and the window size (bp).
#' @param segments_per_chr,mean_segment donor segments per family and chromosome (Poisson mean) and their mean length.
#' @param qtl data frame: chr, pos (bp), effect (per donor copy, in residual SD units).
#' @param taxon_effect,family_sd effect of the last taxon and SD of family effects.
#' @param seed random seed.
#' @return list: tracts, pool_summary, pheno, qtl.
kq_simulate <- function(out_dir = NULL, n_families = 40, lines_per_family = 8, taxa = c("TaxA", "TaxB"), n_chr = 3,
                        chr_len = 60e6, window = 1e5, segments_per_chr = 1.5, mean_segment = 8e6,
                        qtl = data.frame(chr = c("chr1", "chr2"), pos = c(20.05e6, 40.05e6), effect = c(0.9, -0.7)),
                        taxon_effect = 1, family_sd = 0.5, seed = 1) {
  set.seed(seed)
  chrs <- paste0("chr", seq_len(n_chr)); nw <- ceiling(chr_len / window)
  fam_tax <- rep(taxa, length.out = n_families)
  lines <- character(); pools <- character(); grp <- character(); tracts <- list(); dose_q <- list(); fam_of <- integer()
  for (f in seq_len(n_families)) {
    segs <- do.call(rbind, lapply(chrs, function(c) {
      n <- rpois(1, segments_per_chr); if (!n) return(NULL)
      mid <- runif(n, 0, chr_len); len <- pmin(rexp(n, 1 / mean_segment) + window, chr_len / 2)
      data.frame(chr = c, w0 = pmax(floor((mid - len / 2) / window), 0), w1 = pmin(ceiling((mid + len / 2) / window), nw))
    }))
    for (l in seq_len(lines_per_family)) {
      id <- sprintf("%s.%03d_L%02d", fam_tax[f], f, l); pool <- sprintf("POOL%04d", length(pools) + 1)
      st <- setNames(lapply(chrs, function(c) integer(nw)), chrs)
      if (!is.null(segs)) for (k in seq_len(nrow(segs))) if (runif(1) < 0.6) {
        st[[segs$chr[k]]][(segs$w0[k] + 1):segs$w1[k]] <- if (runif(1) < 0.55) 1L else 2L
      }
      for (c in chrs) {                                    # runs -> tracts covering the chromosome
        r <- rle(st[[c]]); e <- cumsum(r$lengths); b <- e - r$lengths
        tracts[[length(tracts) + 1]] <- data.frame(SAMPLE = pool, GROUP = fam_tax[f], CHROM = c, START = b * window,
                                                   END = pmin(e * window, chr_len), STATE = c("B73", "SEG", "DONOR")[r$values + 1])
      }
      dose_q[[id]] <- vapply(seq_len(nrow(qtl)), function(j) st[[qtl$chr[j]]][floor(qtl$pos[j] / window) + 1], 0L)
      lines <- c(lines, id); pools <- c(pools, pool); grp <- c(grp, fam_tax[f]); fam_of <- c(fam_of, f)
    }
  }
  dq <- do.call(rbind, dose_q); if (is.null(dim(dq))) dq <- matrix(dq, ncol = nrow(qtl))
  fam_eff <- rnorm(n_families, 0, family_sd)
  y1 <- (grp == taxa[length(taxa)]) * taxon_effect + drop(dq %*% qtl$effect) + fam_eff[fam_of] + rnorm(length(lines))
  y2 <- (grp == taxa[length(taxa)]) * taxon_effect + fam_eff[fam_of] + rnorm(length(lines))
  n <- length(lines); noisy <- sample(n, min(4, n)); miss <- sample(setdiff(seq_len(n), noisy), min(3, n))
  ctl <- sprintf("B73ctl%02d", 1:5)
  ps <- data.frame(SAMPLE = c(ctl, pools), ROLE = c(rep("control", 5), rep("donor", n)), GROUP = c(rep("B73", 5), grp),
                   SIGMA = round(runif(n + 5, 0.05, 0.1), 3), FLAG = "ok", stringsAsFactors = FALSE)
  ps$FLAG[5 + noisy] <- "NOISY"; ps$SIGMA[5 + noisy] <- 0.2
  ph <- data.frame(Line = lines, TRAIT1 = round(y1, 4), TRAIT2 = round(y2, 4), Sequencing_ID = pools, stringsAsFactors = FALSE)
  ph$Sequencing_ID[miss] <- paste0(ph$Sequencing_ID[miss], "_not_sequenced")
  tr <- do.call(rbind, tracts); tr$START <- as.integer(tr$START); tr$END <- as.integer(tr$END)
  tr <- rbind(tr[0, ], do.call(rbind, lapply(ctl, function(s) data.frame(SAMPLE = s, GROUP = "B73", CHROM = chrs, START = 0L,
                                                                          END = as.integer(chr_len), STATE = "B73"))), tr)
  qtl$pos <- as.integer(qtl$pos)
  out <- list(tracts = tr, pool_summary = ps, pheno = ph, qtl = qtl)
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    data.table::fwrite(tr, file.path(out_dir, "tracts_all.tsv.gz"), sep = "\t")
    data.table::fwrite(ps, file.path(out_dir, "pool_summary.tsv"), sep = "\t")
    data.table::fwrite(ph, file.path(out_dir, "pheno.csv"))
    data.table::fwrite(qtl, file.path(out_dir, "truth_qtl.tsv"), sep = "\t")
  }
  out
}
