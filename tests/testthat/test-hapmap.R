fa_tmp <- function(lines) { f <- tempfile(fileext = ".fasta"); writeLines(lines, f); f }

test_that("identical sequences share the first label", {
  f <- fa_tmp(c(">a","ACGT",">b","ACGT",">c","ACGA"))
  tr <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  m <- bgmyc.hapmap(f, tr)
  expect_identical(names(m), tr$tip.label)
  expect_identical(unname(m), c("a","a","c"))
  unlink(f)
})

test_that("case normalised; gaps and N are literal", {
  f <- fa_tmp(c(">a","acgt",">b","ACGT",">c","ACGN",">d","ACG-"))
  m <- bgmyc.hapmap(f, c("a","b","c","d"))
  expect_identical(unname(m), c("a","a","c","d"))
  unlink(f)
})

test_that("representative follows the requested order", {
  f <- fa_tmp(c(">a","ACGT",">b","ACGT"))
  expect_identical(unname(bgmyc.hapmap(f, c("b","a"))), c("b","b"))
  unlink(f)
})

test_that("coverage and duplicate labels give clear errors", {
  f <- fa_tmp(c(">a","ACGT",">b","ACGT"))
  expect_error(bgmyc.hapmap(f, c("a","b","z")), "does not cover")
  g <- fa_tmp(c(">a","ACGT",">a","ACGT"))
  expect_error(bgmyc.hapmap(g, "a"), "Duplicate")
  unlink(c(f, g))
})

test_that("map feeds collapse/expand; a haplotype is never split", {
  f <- fa_tmp(c(">a","ACGT",">b","ACGT",">c","ACGA",">d","ACGA"))
  tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  m <- bgmyc.hapmap(f, tr)
  cc <- bgmyc.collapse(tr, m)
  expect_identical(cc$n_haplotypes, 2L)
  part <- seq_along(cc$tree$tip.label); names(part) <- cc$tree$tip.label
  ex <- bgmyc.expand(part, m)
  expect_identical(sort(names(ex)), sort(tr$tip.label))
  expect_identical(unname(ex["a"]), unname(ex["b"]))
  unlink(f)
})
