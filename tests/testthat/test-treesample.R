mk <- function(nt, n, seed = 1) { set.seed(seed)
  lapply(seq_len(nt), function(i) { t <- ape::rcoal(n)
  t$tip.label <- paste0("t", seq_len(n)); t }) }

test_that("treesample reports separated ESS blocks", {
  z <- bgmyc.treesample(mk(30, 20), thresholds = c(0.1, 0.3), n_pairs = 40)
  expect_s3_class(z, "bgmyctreesample")
  expect_equal(z$n_trees, 30L); expect_equal(z$n_tips, 20L)
  expect_true(all(c("ess_basic","ess_bulk","ess_tail") %in% names(z$stats)))
  expect_true(all(c("ess_basic","ess_bulk","ess_tail") %in% names(z$thresholds)))
  expect_true(all(vapply(z$pairs, function(p) p$n_pairs >= p$n_informative, logical(1))))
  expect_true(all(vapply(z$pairs, function(p) p$n_nodes_window >= p$n_nodes_used, logical(1))))
})

test_that("multiple pairs per node are produced when nodes are scarce", {
  z <- suppressWarnings(bgmyc.treesample(mk(20, 20), thresholds = 0.3, n_pairs = 60))
  p <- z$pairs[[1]]
  expect_true(p$n_pairs >= p$n_nodes_used)
  if (p$n_nodes_used > 0L) expect_true(p$n_pairs >= 60 || p$n_nodes_used >= 60)
})

test_that("haplotype map and degenerate median are handled", {
  trs <- mk(20, 12, 2); labs <- paste0("t", 1:12)
  hv <- setNames(rep(labs[1:6], each = 2), labs)
  z <- suppressWarnings(bgmyc.treesample(trs, haplotypes = hv, thresholds = 0.2, n_pairs = 20))
  expect_true(!is.null(z$haplotypes)); expect_equal(z$haplotypes$n_multi, 6L)
  expect_warning(bgmyc.treesample(trs, median = list(n_clusters = 2L, expected_vi = 1.5),
                                  thresholds = 0.2, n_pairs = 20), "degenerate")
})

test_that("constant statistics are flagged, not silently NA", {
  t0 <- ape::rcoal(10); trs <- rep(list(t0), 15)
  z <- suppressWarnings(bgmyc.treesample(trs, thresholds = 0.2, n_pairs = 10))
  expect_true(all(z$stats$constant)); expect_true(all(is.na(z$stats$ess_bulk)))
})

test_that("haplotype map accepts vector and data.frame identically", {
  trs <- mk(15, 8, 3); labs <- paste0("t", 1:8)
  hv <- setNames(rep(labs[1:4], each = 2), labs)
  z1 <- suppressWarnings(bgmyc.treesample(trs, haplotypes = hv,
                                          thresholds = 0.2, n_pairs = 10))
  df <- data.frame(tree_label = labs, haplotype_id = unname(hv),
                   stringsAsFactors = FALSE)
  z2 <- suppressWarnings(bgmyc.treesample(trs, haplotypes = df,
                                          thresholds = 0.2, n_pairs = 10))
  expect_equal(z1$haplotypes, z2$haplotypes)
  expect_equal(z1$haplotypes$n_multi, 4L)
})

test_that("uninformative pairs are explained by extreme p, not node count", {
  ## Идентичные деревья: p строго 0 или 1 -> informative ровно 0 при богатом окне.
  ## Детерминированно, без вероятностных предсказаний.
  set.seed(11)
  t0 <- ape::rcoal(100); t0$tip.label <- paste0("t", 1:100)
  trs <- rep(list(t0), 30)
  d0 <- ape::node.depth.edgelength(t0)
  ages <- (max(d0[1:100]) - d0)[101:(100 + t0$Nnode)]
  th <- stats::median(ages)
  z <- suppressWarnings(bgmyc.treesample(trs, thresholds = th, n_pairs = 40))
  pp <- z$pairs[[1]]
  expect_true(pp$n_nodes_window >= 20L)
  expect_equal(pp$n_informative, 0L)
  expect_true(any(grepl("extreme", z$warnings)))
})
