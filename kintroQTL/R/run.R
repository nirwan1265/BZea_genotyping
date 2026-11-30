## Whole workflow for one or more traits, and a Manhattan plot.

#' Manhattan plot of a scan
#' @param scan one scope of \code{kq_scan}.
#' @param threshold -log10 p line (NA: none).
#' @param what "add" (additive) or "dom" (dominance).
#' @param title plot title.  @return a ggplot (needs ggplot2).
kq_manhattan <- function(scan, threshold = NA, what = "add", title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("kq_manhattan needs ggplot2")
  yv <- paste0("mlog10p_", what); r <- scan[!is.na(scan[[yv]]), ]
  r$chr_n <- match(r$chr, unique(scan$chr)); r <- r[order(r$chr_n, r$pos), ]
  cl <- tapply(scan$end, match(scan$chr, unique(scan$chr)), max); off <- c(0, cumsum(cl))[seq_along(cl)]
  r$x <- (r$pos + off[r$chr_n]) / 1e6; mids <- (off + cl / 2) / 1e6
  lam <- median(qchisq(1 - r[[paste0("p_", what)]], 1)) / qchisq(0.5, 1)
  p <- ggplot2::ggplot(r, ggplot2::aes(x = .data$x, y = .data[[yv]], colour = factor(.data$chr_n %% 2))) +
    ggplot2::geom_point(size = 0.7, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c("0" = "#9E9E9E", "1" = "#000000")) +
    ggplot2::scale_x_continuous(breaks = mids, labels = unique(scan$chr), expand = c(0.01, 0)) +
    ggplot2::labs(x = NULL, y = expression(-log[10](italic(P))),
                  title = paste0(if (is.null(title)) "" else paste0(title, "  |  "), sprintf("lambda_GC = %.2f", lam),
                                 if (is.finite(threshold)) sprintf("; threshold %.2f", threshold) else "")) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 1, size = 11),
                   axis.text = ggplot2::element_text(colour = "black"))
  if (is.finite(threshold)) p <- p + ggplot2::geom_hline(yintercept = threshold, linetype = "dotted")
  p
}

#' Run the whole workflow: inputs, scan, permutations, peaks, joint QTL model
#'
#' Writes per trait to \code{out_dir}: \code{scan_<T>.tsv} (and \code{scan_<T>_<GROUP>.tsv}), \code{perm_<T>.tsv},
#' \code{summary_<T>.tsv}, \code{peaks_<T>.tsv}, \code{qtl_<T>.tsv}, \code{qtl_by_taxon_<T>.tsv},
#' \code{qtl_added_<T>.tsv}, \code{qtl2_scan_<T>.tsv}, \code{genes_<T>.tsv} (with \code{gff}) and
#' \code{manhattan_<T>.png} (with ggplot2).
#' @inheritParams kq_read
#' @inheritParams kq_scan
#' @param traits trait columns of \code{pheno}.
#' @param out_dir output folder.
#' @param n_perm permutations (0: no threshold, so no peaks).
#' @param x optional \code{kq_data} (skips \code{kq_read}).
#' @param seed seed of the permutations.
#' @param gap,drop see \code{kq_peaks}.
#' @param alpha genome-wide error rate.
#' @param gff optional GFF3: genes in the QTL intervals.
#' @return invisibly, a list per trait with scan, perm, summary, peaks and joint.
kq_run <- function(tracts, pool_summary, pheno, traits, out_dir, sample_col = "Sequencing_ID", n_perm = 1000, seed = 1,
                   fixed = "TAXON", group = NULL, dominance = TRUE, window = 100000, min_carriers = 20, gap = 5e6,
                   drop = 1.5, alpha = 0.05, gff = NULL, cores = 1, x = NULL, verbose = TRUE) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (is.null(x)) x <- kq_read(tracts, pool_summary, pheno, sample_col, window, min_carriers, verbose)
  w <- function(d, f) if (!is.null(d) && nrow(d)) data.table::fwrite(d, file.path(out_dir, f), sep = "\t")
  out <- list()
  for (t in traits) {
    s <- kq_scan(x, t, fixed, group, dominance = dominance, cores = cores, verbose = verbose)
    for (sc in names(s)) w(s[[sc]], if (sc == "ALL") sprintf("scan_%s.tsv", t) else sprintf("scan_%s_%s.tsv", t, gsub("[^A-Za-z0-9._-]", "_", sc)))
    pm <- if (n_perm > 0) kq_perm(x, t, n_perm, seed, fixed, fixed, group, cores = cores) else NULL
    w(pm, sprintf("perm_%s.tsv", t))
    sm <- kq_summary(s, pm, t, alpha); w(sm, sprintf("summary_%s.tsv", t))
    thr <- if (is.null(pm)) NA else kq_threshold(pm, "ALL", alpha)
    pk <- kq_peaks(s$ALL, thr, gap, drop); w(pk, sprintf("peaks_%s.tsv", t))
    j <- if (nrow(pk)) kq_joint(x, t, pk, thr, s$ALL, if (is.null(fixed)) "TAXON" else fixed, drop, cores = cores, verbose = verbose) else NULL
    if (!is.null(j)) {
      w(j$qtl, sprintf("qtl_%s.tsv", t)); w(j$by_taxon, sprintf("qtl_by_taxon_%s.tsv", t))
      w(j$added, sprintf("qtl_added_%s.tsv", t)); w(j$scan, sprintf("qtl2_scan_%s.tsv", t))
      if (!is.null(gff)) w(kq_genes(data.frame(id = j$qtl$qtl, chr = j$qtl$chr, start = j$qtl$interval_start_Mb * 1e6,
                                               end = j$qtl$interval_end_Mb * 1e6), gff), sprintf("genes_%s.tsv", t))
    }
    if (requireNamespace("ggplot2", quietly = TRUE))
      ggplot2::ggsave(file.path(out_dir, sprintf("manhattan_%s.png", t)), kq_manhattan(s$ALL, thr, title = t),
                      width = 11, height = 4.2, dpi = 200, bg = "white")
    if (verbose) message(sprintf("%s: threshold %.2f, %d peaks, %d QTL", t, thr, nrow(pk), if (is.null(j)) 0L else nrow(j$qtl)))
    out[[t]] <- list(scan = s, perm = pm, summary = sm, peaks = pk, joint = j)
  }
  invisible(out)
}
