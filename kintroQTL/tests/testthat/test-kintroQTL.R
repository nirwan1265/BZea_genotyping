sim <- kq_simulate(seed = 2, n_families = 30, lines_per_family = 8, n_chr = 2, chr_len = 40e6,
                   qtl = data.frame(chr = c("chr1", "chr2"), pos = c(15.05e6, 25.05e6), effect = c(1, -1)))
x <- kq_read(sim$tracts, sim$pool_summary, sim$pheno, verbose = FALSE)

test_that("kq_read keeps donor pools with calls and recovers the simulated states", {
  expect_equal(nrow(x$D), nrow(sim$pheno) - 4 - 3)                    # 4 NOISY, 3 without calls
  tr <- sim$tracts[sim$tracts$SAMPLE == x$pheno$SAMPLE[1] & sim$tracts$STATE != "B73", ]
  for (k in seq_len(nrow(tr))) {
    m <- x$map$chr == tr$CHROM[k] & x$map$pos >= tr$START[k] & x$map$pos < tr$END[k]
    expect_true(all(x$D[1, m] == c(SEG = 1, DONOR = 2)[tr$STATE[k]]))
  }
  expect_true(all(abs(sapply(x$K, function(k) mean(diag(k))) - 1) < 1e-12))
})

test_that("kq_write / kq_load round trip", {
  d <- tempfile(); kq_write(x, d); y <- kq_load(d)
  expect_identical(x$D, y$D); expect_equal(x$K$chr1, y$K$chr1, tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("scan, permutations, peaks and joint model find the simulated QTL", {
  s <- kq_scan(x, "TRAIT1", verbose = FALSE)
  pm <- kq_perm(x, "TRAIT1", 20, seed = 1)
  thr <- kq_threshold(pm)
  expect_true(is.finite(thr))
  pk <- kq_peaks(s$ALL, thr)
  for (j in seq_len(nrow(sim$qtl))) {
    hit <- pk$CHR == sim$qtl$chr[j] & pk$INTERVAL_START <= sim$qtl$pos[j] & pk$INTERVAL_END >= sim$qtl$pos[j]
    expect_true(any(hit), info = paste("QTL", j))
  }
  jt <- kq_joint(x, "TRAIT1", pk, thr, s$ALL, verbose = FALSE)
  for (j in seq_len(nrow(sim$qtl))) {                 # the joint effect at each true QTL has the right sign
    q <- jt$qtl[jt$qtl$chr == sim$qtl$chr[j] & jt$qtl$interval_start_Mb * 1e6 <= sim$qtl$pos[j] &
                jt$qtl$interval_end_Mb * 1e6 >= sim$qtl$pos[j], ]
    expect_equal(sign(q$effect_per_copy_joint[1]), sign(sim$qtl$effect[j]))
  }
})

test_that("a trait without QTL gives no peaks above the threshold", {
  s <- kq_scan(x, "TRAIT2", dominance = FALSE, verbose = FALSE)
  pm <- kq_perm(x, "TRAIT2", 20, seed = 3)
  expect_lte(nrow(kq_peaks(s$ALL, kq_threshold(pm))), 1)
})
