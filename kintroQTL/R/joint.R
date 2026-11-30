## Joint QTL model, conditional scans and per-group effects with R/qtl2 (Broman et al. 2019).

.lod2p <- function(lod, df) -pchisq(2 * log(10) * lod, df, lower.tail = FALSE, log.p = TRUE) / log(10)

#' Joint QTL model and per-taxon effects (R/qtl2)
#'
#' Puts the dose into R/qtl2 as allele probabilities (donor allele = dose / 2, two alleles B and T), with
#' R/qtl2's own LOCO kinship, and at the peaks of the GridLMM scan:
#' \itemize{
#'   \item rescans the genome additively (taxon as covariate) and with per-taxon effects (\code{intcovar});
#'   \item optionally adds QTL inside significant regions by conditional scans (forward selection): only windows
#'     significant in the ordinary scan and with r^2 <= \code{max_r2} to every QTL already in the model;
#'   \item fits each QTL with the taxon and all other QTL as covariates (joint effect per donor copy, SE, LOD),
#'     alone (variance explained) and within each taxon.
#' }
#' @param x a \code{kq_data} object.
#' @param trait trait.
#' @param peaks output of \code{kq_peaks}.
#' @param threshold -log10 p threshold for the conditional scans (NA: none).
#' @param scan the GridLMM scan (\code{kq_scan(...)$ALL}), to report its -log10 p and effect for added QTL.
#' @param taxon column used as covariate and for per-taxon effects.
#' @param drop support interval (LOD drop) for QTL added by conditional scans.
#' @param max_added most QTL the conditional scans may add.
#' @param max_r2 largest r^2 between an added window and the QTL already in the model.
#' @param min_taxon_carriers carriers a taxon needs for its own effect.
#' @param cores cores for R/qtl2.
#' @param verbose print progress.
#' @return list: \code{qtl} (one row per QTL), \code{by_taxon}, \code{added}, \code{scan} (R/qtl2 LOD per window),
#'   \code{conditional} (last conditional scan).
kq_joint <- function(x, trait, peaks, threshold = NA, scan = NULL, taxon = "TAXON", drop = 1.5, max_added = 10,
                     max_r2 = 0.5, min_taxon_carriers = 5, cores = 1, verbose = TRUE) {
  say <- function(...) if (verbose) message(sprintf(...))
  ph <- x$pheno; map <- x$map
  ph <- ph[!is.na(suppressWarnings(as.numeric(ph[[trait]]))) & ph[[1]] %in% rownames(x$D), ]
  ids <- as.character(ph[[1]]); G <- x$D[ids, , drop = FALSE]
  y <- matrix(as.numeric(ph[[trait]]), ncol = 1, dimnames = list(ids, trait))
  tx <- setNames(ph[[taxon]], ids); taxa <- sort(unique(tx))
  covar <- model.matrix(~ factor(tx))[, -1, drop = FALSE]; rownames(covar) <- ids
  intc <- covar
  chrs <- unique(map$chr); cn <- sub("^chr", "", chrs)
  probs <- setNames(lapply(chrs, function(ch) {
    m <- map$Marker[map$chr == ch]; p <- G[, m, drop = FALSE] / 2
    a <- array(NA_real_, c(length(ids), 2, length(m)), dimnames = list(ids, c("B", "T"), m))
    a[, "B", ] <- 1 - p; a[, "T", ] <- p; a
  }), cn)
  attr(probs, "crosstype") <- "risib"; attr(probs, "is_x_chr") <- setNames(rep(FALSE, length(cn)), cn)
  attr(probs, "alleles") <- c("B", "T"); attr(probs, "alleleprobs") <- TRUE
  class(probs) <- c("calc_genoprob", "list")
  pmap <- setNames(lapply(chrs, function(ch) { z <- map[map$chr == ch, ]; setNames(z$pos / 1e6, z$Marker) }), cn)
  say("qtl2 | %s | %d lines | %d windows", trait, length(ids), ncol(G))

  K <- qtl2::calc_kinship(probs, "loco", cores = cores)
  add <- qtl2::scan1(probs, y, K, addcovar = covar, cores = cores)
  int <- qtl2::scan1(probs, y, K, addcovar = covar, intcovar = intc, cores = cores)
  sc <- data.frame(Marker = rownames(add), lod_additive = round(add[, 1], 3), lod_per_taxon = round(int[, 1], 3))
  sc$lod_taxa_differ <- round(sc$lod_per_taxon - sc$lod_additive, 3)
  sc$mlog10p_additive <- round(.lod2p(sc$lod_additive, 1), 3)
  sc <- merge(map[, c("Marker", "chr", "start", "end", "pos", "n_carriers")], sc, by = "Marker", sort = FALSE)

  peaks <- peaks[peaks$TOP_WINDOW %in% map$Marker, ]
  if (!nrow(peaks)) { say("no peaks to fit"); return(list(qtl = NULL, by_taxon = NULL, added = NULL, scan = sc, conditional = NULL)) }
  pk <- data.frame(chr = sub("^chr", "", peaks$CHR), pos = map$pos[match(peaks$TOP_WINDOW, map$Marker)] / 1e6,
                   ci_lo = peaks$INTERVAL_START / 1e6, ci_hi = peaks$INTERVAL_END / 1e6, found_by = "GridLMM scan",
                   Marker = peaks$TOP_WINDOW, gridlmm_mlog10p = peaks$TOP_MLOG10P, gridlmm_beta = peaks$BETA_PER_COPY,
                   stringsAsFactors = FALSE)
  pk$lod <- sc$lod_additive[match(pk$Marker, sc$Marker)]
  Q <- pk$Marker

  ## more QTL inside the significant regions: conditional scans (forward selection)
  thr_cond <- if (is.finite(threshold)) qchisq(10^-threshold, 1, lower.tail = FALSE) / (2 * log(10)) else NA
  added <- list(); cs <- NULL
  if (!is.na(thr_cond) && max_added > 0) {
    marg <- setNames(sc$lod_additive, sc$Marker)[colnames(G)]
    for (rnd in seq_len(max_added)) {
      cs <- qtl2::scan1(probs, y, K, addcovar = cbind(covar, G[, Q, drop = FALSE] / 2), cores = cores)
      r2 <- suppressWarnings(apply(cor(G, G[, Q, drop = FALSE])^2, 1, max)); r2[is.na(r2)] <- 1
      ok <- rownames(cs)[marg[rownames(cs)] > thr_cond & r2[rownames(cs)] <= max_r2]
      if (!length(ok)) break
      best <- ok[which.max(cs[ok, 1])]
      if (cs[best, 1] <= thr_cond) break
      ch <- sub("^chr", "", map$chr[match(best, map$Marker)]); pos <- map$pos[match(best, map$Marker)] / 1e6
      cs2 <- cs; cs2[!rownames(cs2) %in% ok, 1] <- 0
      ci <- tryCatch(qtl2::lod_int(cs2, pmap, chr = ch, drop = drop), error = function(e) NULL)
      lo <- if (is.null(ci)) pos else ci[1, "ci_lo"]; hi <- if (is.null(ci)) pos else ci[1, "ci_hi"]
      added[[rnd]] <- data.frame(trait = trait, round = rnd, qtl = best, chr = paste0("chr", ch), pos_Mb = pos,
                                 lod_conditional = round(cs[best, 1], 2), mlog10p_conditional = round(.lod2p(cs[best, 1], 1), 2),
                                 max_r2_with_earlier_qtl = round(r2[best], 2))
      say("conditional scan %d: added %s (conditional LOD %.2f)", rnd, best, cs[best, 1])
      gi <- if (!is.null(scan)) match(best, scan$Marker) else NA
      pk <- rbind(pk, data.frame(chr = ch, pos = pos, ci_lo = lo, ci_hi = hi, found_by = "conditional scan", Marker = best,
                                 gridlmm_mlog10p = if (is.na(gi)) NA else -log10(scan$p_add[gi]),
                                 gridlmm_beta = if (is.na(gi)) NA else scan$beta_add[gi],
                                 lod = sc$lod_additive[match(best, sc$Marker)], stringsAsFactors = FALSE))
      Q <- c(Q, best)
    }
  }
  pk <- pk[order(match(pk$chr, cn), pk$pos), ]; Q <- pk$Marker

  ## joint model and per-taxon effects
  ctr <- cbind(mu = c(1, 1), a = c(-1, 1))          # a = effect per donor copy
  qdose <- G[, Q, drop = FALSE] / 2; yv <- var(y[, 1])
  rows <- list(); trows <- list()
  for (i in seq_along(Q)) {
    q <- Q[i]; ch <- pk$chr[i]
    pr_q <- qtl2::pull_genoprobpos(probs, map = pmap, chr = ch, pos = pk$pos[i])
    others <- qdose[, setdiff(Q, q), drop = FALSE]
    f <- qtl2::fit1(pr_q, y, K[[ch]], addcovar = cbind(covar, others), contrasts = ctr)
    fs <- qtl2::fit1(pr_q, y, K[[ch]], addcovar = covar, contrasts = ctr)
    li <- sc$lod_taxa_differ[sc$Marker == q]; l1 <- sc$lod_additive[sc$Marker == q]
    rows[[q]] <- data.frame(trait = trait, qtl = q, chr = paste0("chr", ch), pos_Mb = pk$pos[i],
                            interval_start_Mb = pk$ci_lo[i], interval_end_Mb = pk$ci_hi[i], found_by = pk$found_by[i],
                            carriers = sum(G[, q] > 0), gridlmm_mlog10p = round(pk$gridlmm_mlog10p[i], 2),
                            gridlmm_effect_per_copy = round(pk$gridlmm_beta[i], 3),
                            lod = round(l1, 2), mlog10p = round(.lod2p(l1, 1), 2),
                            lod_joint = round(f$lod, 2), mlog10p_joint = round(.lod2p(f$lod, 1), 2),
                            effect_per_copy_joint = round(unname(f$coef["a"]), 3), se = round(unname(f$SE["a"]), 3),
                            lod_taxa_differ = round(li, 2), mlog10p_taxa_differ = round(.lod2p(li, length(taxa) - 1), 2),
                            pve_alone = round(var(G[, q] * fs$coef["a"]) / yv, 4), stringsAsFactors = FALSE)
    for (t in taxa) {
      s <- names(tx)[tx == t]; car <- sum(G[s, q] > 0)
      r <- data.frame(trait = trait, qtl = q, taxon = t, lines = length(s), carriers = car, seg = sum(G[s, q] == 1),
                      donor = sum(G[s, q] == 2), effect_per_copy = NA_real_, se = NA_real_, lod = NA_real_)
      if (car >= min_taxon_carriers) {
        oc <- qdose[s, setdiff(Q, q), drop = FALSE]
        oc <- oc[, apply(oc, 2, function(z) length(unique(z)) > 1 && abs(suppressWarnings(cor(z, G[s, q]))) < 0.9), drop = FALSE]
        ft <- tryCatch(qtl2::fit1(pr_q[s, , drop = FALSE], y[s, , drop = FALSE], K[[ch]][s, s],
                                  addcovar = if (ncol(oc)) oc else NULL, contrasts = ctr), error = function(e) NULL)
        if (!is.null(ft)) { r$effect_per_copy <- round(unname(ft$coef["a"]), 3); r$se <- round(unname(ft$SE["a"]), 3); r$lod <- round(ft$lod, 2) }
      }
      trows[[paste(q, t)]] <- r
    }
  }
  list(qtl = do.call(rbind, unname(rows)), by_taxon = do.call(rbind, unname(trows)),
       added = if (length(added)) do.call(rbind, added) else NULL, scan = sc,
       conditional = if (is.null(cs)) NULL else data.frame(Marker = rownames(cs), lod_conditional = round(cs[, 1], 3)))
}
