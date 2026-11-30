## From kintro calls to genotypes: donor dose per window, SEG indicator, window map, LOCO kinship.

.CODE <- c(B73 = 0L, SEG = 1L, DONOR = 2L)

.chrom_order <- function(chroms) {
  n <- suppressWarnings(as.integer(sub("^chr", "", chroms)))
  chroms[order(is.na(n), n, chroms)]
}

.as_table <- function(x, sep = "auto") {
  if (is.data.frame(x)) return(as.data.frame(x, stringsAsFactors = FALSE))
  data.table::fread(x, data.table = FALSE, sep = sep)
}

#' Read kintro calls and phenotypes into genotypes for mapping
#'
#' @param tracts kintro \code{tracts_all.tsv.gz} (SAMPLE GROUP CHROM START END STATE), path or data frame.
#' @param pool_summary kintro \code{pool_summary.tsv} (SAMPLE ROLE GROUP ... FLAG), path or data frame.
#' @param pheno phenotypes, path (CSV) or data frame: column 1 = line/plot ID, trait columns, and a column
#'   (\code{sample_col}) naming the sequenced pool of each line.
#' @param sample_col column of \code{pheno} with the kintro SAMPLE name.
#' @param window window size (bp) of the calls.
#' @param min_carriers keep windows where at least this many lines carry donor (SEG or DONOR).
#' @param verbose print what was kept.
#' @return a \code{kq_data} object: \code{pheno} (kept rows, plus TAXON = kintro GROUP and SAMPLE),
#'   \code{D} dose (0 B73, 1 SEG, 2 DONOR), \code{S} SEG indicator, \code{map}, \code{K} (LOCO kinship per chromosome).
#' @details Lines are kept if their pool is a donor pool with FLAG "ok". Dose is the expected number of donor
#'   alleles per plant (a SEG pool holds 1/4 AA, 1/2 AB, 1/4 BB plants). The kinship for chromosome c is
#'   Z Z' / p from the centred dose of every varying window on the other chromosomes, scaled to mean diagonal 1.
kq_read <- function(tracts, pool_summary, pheno, sample_col = "Sequencing_ID", window = 100000,
                    min_carriers = 20, verbose = TRUE) {
  P <- .as_table(pool_summary)
  ph <- if (is.data.frame(pheno)) pheno else data.table::fread(pheno, data.table = FALSE, encoding = "UTF-8")
  if (!sample_col %in% names(ph)) stop("pheno has no column ", sample_col)
  s <- as.character(ph[[sample_col]])
  i <- match(s, P$SAMPLE)
  why <- ifelse(is.na(i), "no k-mer calls", ifelse(P$ROLE[i] != "donor", "not a donor pool",
                ifelse(P$FLAG[i] != "ok", "low-depth (NOISY)", "kept")))
  if (verbose) message(sprintf("phenotyped lines: %d | %s", nrow(ph),
                               paste(names(table(why)), table(why), sep = ": ", collapse = ", ")))
  keep <- why == "kept"
  ph <- ph[keep, , drop = FALSE]; sids <- s[keep]; lines <- as.character(ph[[1]])
  ph$TAXON <- P$GROUP[match(sids, P$SAMPLE)]; ph$SAMPLE <- sids

  tr <- .as_table(tracts)
  clen <- tapply(as.numeric(tr$END), tr$CHROM, max)               # each pool's tracts cover every chromosome
  chroms <- .chrom_order(names(clen)); clen <- clen[chroms]
  W <- window; nw <- ceiling(clen / W); idx <- c(0, cumsum(nw))[seq_along(nw)]; names(idx) <- chroms
  win_chr <- rep(chroms, nw); win_b <- unlist(lapply(nw, function(n) (seq_len(n) - 1) * W))
  win_e <- pmin(win_b + W, clen[win_chr])
  D <- matrix(0L, length(lines), length(win_chr))
  tr <- tr[tr$SAMPLE %in% sids & tr$STATE != "B73", ]
  row <- match(tr$SAMPLE, sids); st <- .CODE[tr$STATE]; b <- as.numeric(tr$START); e <- as.numeric(tr$END)
  w0 <- idx[tr$CHROM] + (b + W %/% 2) %/% W                         # windows whose midpoint lies in [b, e)
  w1 <- idx[tr$CHROM] + pmax((e - W %/% 2 + W - 1) %/% W, 0)
  for (k in which(w1 > w0)) D[row[k], (w0[k] + 1):w1[k]] <- st[k]
  names_w <- paste0(win_chr, ":", (win_b + win_e) %/% 2)
  rownames(D) <- lines; colnames(D) <- names_w
  ncar <- colSums(D > 0); ok <- ncar >= min_carriers
  if (verbose) message(sprintf("windows: %d | with >= %d carrier lines: %d", ncol(D), min_carriers, sum(ok)))

  ## LOCO kinship from every varying window on the other chromosomes
  vary <- apply(D, 2, function(x) any(x != x[1]))
  K <- lapply(chroms, function(c) {
    cols <- vary & win_chr != c
    Z <- D[, cols, drop = FALSE] * 1; Z <- sweep(Z, 2, colMeans(Z))
    k <- tcrossprod(Z) / sum(cols); k / mean(diag(k))
  })
  names(K) <- chroms

  Dk <- D[, ok, drop = FALSE]
  map <- data.frame(Marker = names_w[ok], chr = win_chr[ok], start = win_b[ok] + 1, end = win_e[ok],
                    pos = (win_b[ok] + win_e[ok]) %/% 2, n_carriers = ncar[ok], n_seg = colSums(Dk == 1),
                    n_donor = colSums(Dk == 2), stringsAsFactors = FALSE, row.names = NULL)
  S <- (Dk == 1) * 1; storage.mode(Dk) <- "double"
  structure(list(pheno = ph, D = Dk, S = S, map = map, K = K), class = "kq_data")
}

#' Print a kq_data object
#' @param x a \code{kq_data} object.
#' @param ... unused.
#' @export
print.kq_data <- function(x, ...) {
  tx <- table(x$pheno$TAXON)
  cat(sprintf("kq_data: %d lines, %d windows on %d chromosomes\n  groups: %s\n", nrow(x$D), ncol(x$D),
              length(unique(x$map$chr)), paste(names(tx), tx, collapse = ", ")))
  invisible(x)
}

#' Write a kq_data object as plain files (the layout of BZea step 25)
#'
#' Writes \code{geno_dosage.csv}, \code{geno_seg.csv}, \code{window_map.tsv}, \code{pheno.csv} and
#' \code{K_matrix_chr<N>.txt}, e.g. to share inputs across cluster jobs. \code{kq_load} reads them back.
#' @param x a \code{kq_data} object.
#' @param dir output folder.
kq_write <- function(x, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  g <- function(M) data.frame(Line = rownames(M), M, check.names = FALSE)
  data.table::fwrite(g(x$D), file.path(dir, "geno_dosage.csv"))
  data.table::fwrite(g(x$S), file.path(dir, "geno_seg.csv"))
  data.table::fwrite(x$map, file.path(dir, "window_map.tsv"), sep = "\t")
  data.table::fwrite(x$pheno, file.path(dir, "pheno.csv"))
  for (c in names(x$K)) {
    k <- as.data.frame(round(x$K[[c]], 6)); names(k) <- rownames(x$D)
    data.table::fwrite(cbind(data.frame(ID = rownames(x$D)), k),
                       file.path(dir, sprintf("K_matrix_chr%s.txt", sub("^chr", "", c))))
  }
  invisible(dir)
}

#' Read inputs written by \code{kq_write} (or BZea step 25)
#' @param dir folder with geno_dosage.csv, geno_seg.csv, window_map.tsv, pheno.csv, K_matrix_chr*.txt.
kq_load <- function(dir) {
  rg <- function(f) {
    g <- data.table::fread(file.path(dir, f), data.table = FALSE)
    X <- as.matrix(g[, -1, drop = FALSE]); storage.mode(X) <- "double"; rownames(X) <- g[[1]]; X
  }
  D <- rg("geno_dosage.csv"); S <- rg("geno_seg.csv")
  map <- data.table::fread(file.path(dir, "window_map.tsv"), data.table = FALSE)
  ph <- data.table::fread(file.path(dir, "pheno.csv"), data.table = FALSE)
  chrs <- unique(map$chr)
  K <- lapply(chrs, function(chr) {
    k <- data.table::fread(file.path(dir, sprintf("K_matrix_chr%s.txt", sub("^chr", "", chr))), data.table = FALSE)
    m <- as.matrix(k[, -1]); rownames(m) <- k[[1]]; colnames(m) <- k[[1]]; m
  })
  names(K) <- chrs
  structure(list(pheno = ph, D = D, S = S, map = map, K = K), class = "kq_data")
}
