# tests/testthat/test-collapse.R
mkmap_c <- function(labs, k = 4L)
  stats::setNames(rep(labs[seq_len(k)], length.out = length(labs)), labs)

test_that("коллапс: типсы = представители, дерево ультраметрично и бинарно", {
  set.seed(41); tr <- ape::rcoal(12)
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 4L))
  expect_equal(length(cc$tree$tip.label), 4L)
  expect_setequal(cc$tree$tip.label, cc$reps)
  expect_true(ape::is.ultrametric(cc$tree))
  expect_true(ape::is.binary(cc$tree))
  expect_equal(cc$n_collapsed, 8L)
})

test_that("туда-обратно: вектор меток возвращается точно", {
  set.seed(42); tr <- ape::rcoal(12)
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 4L))
  part <- stats::setNames(c(1L, 1L, 2L, 2L), cc$reps)
  ind <- bgmyc.expand(part, cc)
  expect_equal(length(ind), 12L)
  expect_identical(unname(ind[cc$reps]), unname(part))
})

test_that("туда-обратно: список кластеров (формат bgmyc.point)", {
  set.seed(43); tr <- ape::rcoal(12)
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 4L))
  cl <- list(cc$reps[1:2], cc$reps[3:4])
  ex <- bgmyc.expand(cl, cc)
  expect_equal(length(ex), 2L)
  expect_setequal(unlist(ex, use.names = FALSE), tr$tip.label)
  # каждый кластер содержит ВСЕ особи своих гаплотипов (по 3 особи на гаплотип)
  expect_equal(lengths(ex), c(6L, 6L))
  # сужение обратно на представителей даёт исходные кластеры
  back <- lapply(ex, function(l) intersect(l, cc$reps))
  expect_equal(lapply(back, sort), lapply(cl, sort))
})

test_that("гаплотип никогда не разрывается", {
  set.seed(44); tr <- ape::rcoal(15)
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 5L))
  part <- stats::setNames(seq_along(cc$reps), cc$reps)
  ind <- bgmyc.expand(part, cc)
  groups <- split(unname(ind), unname(cc$map))
  expect_true(all(vapply(groups, function(z) length(unique(z)) == 1L, logical(1))))
})

test_that("без дубликатов дерево не меняется", {
  set.seed(45); tr <- ape::rcoal(8)
  cc <- bgmyc.collapse(tr, stats::setNames(tr$tip.label, tr$tip.label))
  expect_equal(cc$n_collapsed, 0L)
  expect_setequal(cc$tree$tip.label, tr$tip.label)
})

test_that("карта в формате haplotypes.csv эквивалентна именованному вектору", {
  set.seed(46); tr <- ape::rcoal(12)
  i2r <- mkmap_c(tr$tip.label, 4L)
  df <- data.frame(haplotype_id = match(unname(i2r), unique(unname(i2r))),
                   tree_label = names(i2r),
                   is_representative = names(i2r) %in% unique(unname(i2r)),
                   stringsAsFactors = FALSE)
  c1 <- bgmyc.collapse(tr, i2r); c2 <- bgmyc.collapse(tr, df)
  expect_identical(c2$map, c1$map)
  expect_setequal(c2$tree$tip.label, c1$tree$tip.label)
})

test_that("ошибки: непокрытые типсы, неидемпотентность, чужие метки", {
  set.seed(47); tr <- ape::rcoal(10)
  bad <- mkmap_c(tr$tip.label, 3L); bad <- bad[-1L]
  expect_error(bgmyc.collapse(tr, bad))
  bad2 <- mkmap_c(tr$tip.label, 3L); bad2[1L] <- tr$tip.label[2L]
  expect_error(bgmyc.collapse(tr, bad2))
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 3L))
  expect_error(bgmyc.expand(stats::setNames(1:3, paste0("x", 1:3)), cc))
})

test_that("интеграция: коллапс -> цепь -> медиана -> разворачивание", {
  set.seed(48); tr <- ape::rcoal(20)
  cc <- bgmyc.collapse(tr, mkmap_c(tr$tip.label, 6L))
  r <- suppressMessages(bgmyc.singlephy(cc$tree, mcmc = 300, burnin = 30, thinning = 10))
  m <- bgmyc.median(bgmyc.partitions(r))
  ind <- bgmyc.expand(m$partition, cc)
  expect_equal(length(ind), 20L)
  expect_setequal(names(ind), tr$tip.label)
  expect_equal(length(unique(ind)), m$n_clusters)
})
