## Genome scan with GridLMM (Runcie and Crawford 2019): additive and dominance tests, permutation thresholds.

.trait_data <- function(x, trait, fixed, strata, group) {
  ph <- x$pheno
  if (!trait %in% names(ph)) stop("trait ", trait, " not in the phenotypes")
  d <- data.frame(Line = as.character(ph[[1]]), y = suppressWarnings(as.numeric(ph[[trait]])), stringsAsFactors = FALSE)
  d$STRATA <- if (is.null(strata)) factor(rep("all", nrow(d))) else factor(ph[[strata]])
  if (!is.null(group)) d$GROUP <- as.character(ph[[group]])
  d$FIX <- if (is.null(fixed)) factor(rep("all", nrow(d))) else factor(ph[[fixed]])
  d[!is.na(d$y) & d$Line %in% rownames(x$D), ]
}

.scopes <- function(d, group, min_n) {
  sc <- "ALL"
  if (!is.null(group)) { n <- table(d$GROUP); sc <- c(sc, sort(names(n)[n >= min_n])) }
  sc
}
.scope_rows <- function(d, sc) if (sc == "ALL") seq_len(nrow(d)) else which(d$GROUP == sc)

## windows tested in a scope: enough carriers and the dose varies; dominance needs >= 5 SEG and >= 5 DONOR lines
.scope_windows <- function(x, d, rows, sc, min_carriers) {
  Dk <- x$D[d$Line[rows], , drop = FALSE]
  car <- colSums(Dk > 0); v <- apply(Dk, 2, function(z) length(unique(z)) > 1)
  keep <- v & car >= (if (sc == "ALL") 1 else min_carriers)
  dom_ok <- colSums(x$S[d$Line[rows], , drop = FALSE]) >= 5 & colSums(Dk == 2) >= 5
  list(keep = keep, dom_ok = dom_ok, car = car)
}

## one scope, one chromosome; reuses the kinship decomposition (V_setup) when given
.scan_chr <- function(x, d, chr, keep, dom_ok, dominance, cores, V_setup = NULL) {
  map <- x$map
  mk <- map$Marker[map$chr == chr & keep[map$Marker]]
  if (length(mk) < 1) return(NULL)
  d$FIX <- droplevels(d$FIX)
  fml <- if (nlevels(d$FIX) > 1) y ~ FIX + (1 | Line) else y ~ 1 + (1 | Line)
  K <- x$K[[chr]][d$Line, d$Line]
  add <- GridLMM::GridLMM_GWAS(formula = fml, test_formula = ~1, reduced_formula = ~0, data = d,
                               X = x$D[d$Line, mk, drop = FALSE], X_ID = "Line", relmat = list(Line = K),
                               method = "ML", centerX = FALSE, scaleX = FALSE, fillNAX = FALSE,
                               V_setup = V_setup, mc.cores = cores, verbose = FALSE)
  nb <- ncol(add$setup$X_cov)                       # fixed covariates; the window's effect is beta.(nb+1)
  res <- data.frame(Marker = mk, p_add = add$results$p_value_ML, beta_add = add$results[[paste0("beta.", nb + 1)]],
                    h2 = add$results$Line.ML, p_dom = NA_real_, c_dom = NA_real_)
  md <- mk[dom_ok[mk]]
  if (dominance && length(md) > 0) {
    ## y ~ dose + SEG against y ~ dose (1 df); c = d/2, the effect of SEG beyond the additive dose
    st <- add$setup
    Xd <- x$D[d$Line, md, drop = FALSE]; Xs <- x$S[d$Line, md, drop = FALSE]
    run <- utils::getFromNamespace("run_GridLMM_GWAS", "GridLMM")
    dom <- run(st$Y, st$X_cov, list(Xd, Xs), list(Xd), rep(0, nb + 2), NULL, st$V_setup, st$h2_start,
               0.01, 0.99, st$proximal_markers, st$proximal_Xs, "ML", cores, FALSE)
    i <- match(md, res$Marker)
    res$p_dom[i] <- dom$p_value_ML
    res$c_dom[i] <- dom[[paste0("beta.", nb + 2)]]
  }
  list(res = res, V_setup = add$setup$V_setup)
}

#' Genome scan of one trait (GridLMM)
#'
#' Model per window: \code{y ~ [fixed] + (1|Line) + b * dose}, with the LOCO kinship of the window's chromosome,
#' fitted by maximum likelihood on GridLMM's grid of heritabilities; 1-df likelihood-ratio test. With
#' \code{dominance = TRUE} also \code{y ~ ... + b * dose + c * SEG} against the additive model (c = d/2: c > 0
#' the donor allele is partly dominant, c < 0 partly recessive).
#' @param x a \code{kq_data} object.
#' @param trait trait column of \code{x$pheno}.
#' @param fixed fixed-effect column (default TAXON; NULL for none). Within a group it is used only if it varies there.
#' @param group optional column (e.g. TAXON): also scan each group with at least \code{min_n} lines.
#' @param min_carriers donor carriers a window needs within a group scan.
#' @param min_n smallest group that gets its own scan.
#' @param dominance also test dominance.
#' @param cores cores for GridLMM.
#' @param verbose print progress.
#' @return a named list of data frames, one per scope ("ALL", then the groups).
kq_scan <- function(x, trait, fixed = "TAXON", group = NULL, min_n = 20, min_carriers = 10, dominance = TRUE,
                    cores = 1, verbose = TRUE) {
  d0 <- .trait_data(x, trait, fixed, fixed, group)
  out <- list()
  for (sc in .scopes(d0, group, min_n)) {
    t0 <- Sys.time(); rows <- .scope_rows(d0, sc); d <- d0[rows, ]
    w <- .scope_windows(x, d0, rows, sc, min_carriers); r <- list()
    for (chr in unique(x$map$chr)) r[[chr]] <- .scan_chr(x, d, chr, w$keep, w$dom_ok, dominance, cores)$res
    res <- merge(x$map[, c("Marker", "chr", "start", "end", "pos")], data.table::rbindlist(r), by = "Marker", sort = FALSE)
    res$n_plots <- nrow(d); res$n_carriers <- w$car[res$Marker]
    res$n_seg <- colSums(x$S[d$Line, res$Marker, drop = FALSE]); res$n_donor <- colSums(x$D[d$Line, res$Marker, drop = FALSE] == 2)
    res$mlog10p_add <- -log10(res$p_add); res$mlog10p_dom <- -log10(res$p_dom)
    out[[sc]] <- res
    if (verbose) message(sprintf("%s %s: %d lines, %d windows, %.1f min", trait, sc, nrow(d), nrow(res),
                                 as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  out
}

#' Permutations for a genome-wide threshold
#'
#' Shuffles the trait within \code{strata} (the "ALL" scope) or within each group, rescans (additive test only)
#' and keeps the genome-wide maximum -log10 p. Split many permutations over jobs with different seeds and
#' \code{rbind} the results.
#' @inheritParams kq_scan
#' @param n_perm permutations.
#' @param seed random seed.
#' @param strata column to shuffle within in the ALL scope (default: \code{fixed}).
#' @return data frame: seed, perm, scope, max_mlog10p_add.
kq_perm <- function(x, trait, n_perm, seed = 1, fixed = "TAXON", strata = fixed, group = NULL, min_n = 20,
                    min_carriers = 10, cores = 1) {
  d0 <- .trait_data(x, trait, fixed, strata, group)
  scopes <- .scopes(d0, group, min_n); set.seed(seed)
  W <- lapply(scopes, function(sc) .scope_windows(x, d0, .scope_rows(d0, sc), sc, min_carriers)); names(W) <- scopes
  Vs <- list(); out <- list()
  for (b in seq_len(n_perm)) {
    for (sc in scopes) {
      rows <- .scope_rows(d0, sc); d <- d0[rows, ]
        blk <- if (sc == "ALL") d$STRATA else rep(1, nrow(d))
      for (g in unique(blk)) { i <- which(blk == g); d$y[i] <- d$y[i][sample.int(length(i))] }
      m <- 0
      for (chr in unique(x$map$chr)) {
        key <- paste(sc, chr)
        r <- .scan_chr(x, d, chr, W[[sc]]$keep, W[[sc]]$dom_ok, FALSE, cores, V_setup = Vs[[key]])
        if (is.null(r)) next
        Vs[[key]] <- r$V_setup                  # the kinship decomposition does not depend on y
        m <- max(m, -log10(min(r$res$p_add)))
      }
      out[[length(out) + 1]] <- data.frame(seed = seed, perm = b, scope = sc, max_mlog10p_add = m)
    }
  }
  as.data.frame(data.table::rbindlist(out))
}

#' Genome-wide threshold from permutations
#' @param perm output of \code{kq_perm} (one or several, rbind-ed).
#' @param scope scope.
#' @param alpha genome-wide error rate.
#' @param min_perm fewer permutations give NA.
#' @return the (1 - alpha) quantile of the permutation maxima (-log10 p).
kq_threshold <- function(perm, scope = "ALL", alpha = 0.05, min_perm = 20) {
  pp <- perm$max_mlog10p_add[perm$scope == scope]
  if (length(pp) < min_perm) return(NA_real_)
  unname(quantile(pp, 1 - alpha))
}

#' One-line summary per scope: threshold, top window, windows above the threshold
#' @param scan output of \code{kq_scan}.
#' @param perm output of \code{kq_perm} (or NULL).
#' @param trait trait name for the table.
#' @param alpha genome-wide error rate.
kq_summary <- function(scan, perm = NULL, trait = NA, alpha = 0.05) {
  do.call(rbind, lapply(names(scan), function(sc) {
    res <- scan[[sc]]; thr <- if (is.null(perm)) NA_real_ else kq_threshold(perm, sc, alpha)
    top <- res[which.min(res$p_add), ]
    data.frame(trait = trait, scope = sc, plots = top$n_plots, windows = nrow(res),
               permutations = if (is.null(perm)) 0L else sum(perm$scope == sc), threshold = round(thr, 2),
               top_window = top$Marker, top_mlog10p = round(top$mlog10p_add, 2), top_beta = round(top$beta_add, 2),
               n_above = if (is.finite(thr)) sum(res$mlog10p_add > thr) else NA, lambda_gc = round(
                 median(qchisq(1 - res$p_add, 1)) / qchisq(0.5, 1), 3))
  }))
}
