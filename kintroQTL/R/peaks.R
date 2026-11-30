## Peaks from a scan, support intervals, and genes inside them.

#' Peaks and support intervals from a scan
#'
#' Windows above \code{threshold} are joined into a region when less than \code{gap} bp apart on a chromosome.
#' Each region's top window gets a support interval: the run of windows around it within \code{drop}
#' (-log10 p units) of its top value. A region whose interval overlaps a stronger region's is dropped.
#' @param scan one scope of \code{kq_scan} (e.g. \code{scan$ALL}).
#' @param threshold -log10 p threshold (e.g. \code{kq_threshold}).
#' @param gap windows closer than this (bp) join one region.
#' @param drop support interval: -log10 p units below the top window.
#' @return data frame: PEAK CHR SIG_START SIG_END TOP_WINDOW TOP_MLOG10P BETA_PER_COPY INTERVAL_START INTERVAL_END.
kq_peaks <- function(scan, threshold, gap = 5e6, drop = 1.5) {
  empty <- data.frame(PEAK = integer(), CHR = character(), SIG_START = numeric(), SIG_END = numeric(),
                      TOP_WINDOW = character(), TOP_MLOG10P = numeric(), BETA_PER_COPY = numeric(),
                      INTERVAL_START = numeric(), INTERVAL_END = numeric(), stringsAsFactors = FALSE)
  if (!is.finite(threshold)) return(empty)
  pk <- list()
  for (c in unique(scan$chr)) {
    ws <- scan[scan$chr == c, ]; ws <- ws[order(ws$start, ws$end), ]
    m <- ws$mlog10p_add; sig <- which(m > threshold)
    if (!length(sig)) next
    grp <- cumsum(c(TRUE, ws$start[sig[-1]] - ws$end[sig[-length(sig)]] > gap))
    for (gi in split(sig, grp)) {
      top <- gi[which.max(m[gi])]; lo <- top; hi <- top
      while (lo > 1 && m[lo - 1] >= m[top] - drop) lo <- lo - 1
      while (hi < nrow(ws) && m[hi + 1] >= m[top] - drop) hi <- hi + 1
      pk[[length(pk) + 1]] <- data.frame(CHR = c, SIG_START = ws$start[gi[1]], SIG_END = ws$end[gi[length(gi)]],
                                         TOP_WINDOW = ws$Marker[top], TOP_MLOG10P = m[top], BETA_PER_COPY = ws$beta_add[top],
                                         INTERVAL_START = ws$start[lo], INTERVAL_END = ws$end[hi], stringsAsFactors = FALSE)
    }
  }
  if (!length(pk)) return(empty)
  pk <- do.call(rbind, pk); pk <- pk[order(-pk$TOP_MLOG10P), ]
  keep <- logical(nrow(pk))
  for (i in seq_len(nrow(pk))) {                       # one peak per region
    k <- which(keep)
    keep[i] <- !any(pk$CHR[k] == pk$CHR[i] & pk$INTERVAL_START[i] <= pk$INTERVAL_END[k] & pk$INTERVAL_END[i] >= pk$INTERVAL_START[k])
  }
  pk <- pk[keep, ]; rownames(pk) <- NULL
  cbind(PEAK = seq_len(nrow(pk)), pk)
}

#' Genes inside intervals, from a GFF3
#' @param intervals data frame with \code{chr}, \code{start}, \code{end} (bp) and an \code{id} column
#'   (e.g. from \code{kq_peaks}: \code{data.frame(id = p$PEAK, chr = p$CHR, start = p$INTERVAL_START, end = p$INTERVAL_END)}).
#' @param gff path of a GFF3 file (genes = feature type "gene").
#' @return data frame: id chr gene gene_start gene_end name description.
kq_genes <- function(intervals, gff) {
  g <- data.table::fread(cmd = sprintf("grep -v '^#' %s", shQuote(gff)), header = FALSE, sep = "\t", quote = "",
                         data.table = FALSE)
  g <- g[g$V3 == "gene", ]; g$chr <- sub("^chr", "", g$V1)
  attr1 <- function(a, key) ifelse(grepl(paste0(key, "="), a), sub(paste0(".*", key, "=([^;]+).*"), "\\1", a), "")
  out <- lapply(seq_len(nrow(intervals)), function(i) {
    x <- g[g$chr == sub("^chr", "", intervals$chr[i]) & g$V5 >= intervals$start[i] & g$V4 <= intervals$end[i], ]
    if (!nrow(x)) return(NULL)
    id <- attr1(x$V9, "gene_id"); id[id == ""] <- sub("^gene:", "", attr1(x$V9, "ID")[id == ""])
    data.frame(id = intervals$id[i], chr = intervals$chr[i], gene = id, gene_start = x$V4, gene_end = x$V5,
               name = vapply(attr1(x$V9, "Name"), URLdecode, ""), description = vapply(attr1(x$V9, "description"), URLdecode, ""),
               stringsAsFactors = FALSE, row.names = NULL)
  })
  do.call(rbind, out)
}
