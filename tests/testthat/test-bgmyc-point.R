# tests/testthat/test-bgmyc-point.R
mkpm <- function(labs, vals = list()) {
  m <- diag(length(labs)); dimnames(m) <- list(labs, labs)
  for (nm in names(vals)) {
    ij <- strsplit(nm, "-", fixed = TRUE)[[1]]
    m[ij[1], ij[2]] <- m[ij[2], ij[1]] <- vals[[nm]]
  }
  class(m) <- "bgmycprobmat"; m
}

test_that("два чётких вида разделяются", {
  m <- mkpm(c("A","B","C","D"), list("A-B" = 1, "C-D" = 1))
  res <- bgmyc.point(m, 0.5)
  expect_length(res, 2)
  expect_setequal(unlist(res), c("A","B","C","D"))
})

test_that("при P=1 все кончики — один вид", {
  m <- mkpm(c("A","B","C"), list("A-B"=1, "A-C"=1, "B-C"=1))
  res <- bgmyc.point(m, 0.5)
  expect_length(res, 1); expect_setequal(res[[1]], c("A","B","C"))
})

test_that("нулевые вероятности дают синглтоны", {
  expect_length(bgmyc.point(mkpm(c("A","B","C")), 0.5), 3)
})

test_that("мостик объединяет вопреки P(A,C)=0 — транзитивность", {
  m <- mkpm(c("A","B","C"), list("A-B"=0.9, "B-C"=0.9))
  expect_equal(as.numeric(m["A","C"]), 0)
  res <- bgmyc.point(m, 0.5)
  expect_length(res, 1); expect_setequal(res[[1]], c("A","B","C"))
})

test_that("крошечная ненулевая вероятность работает мостиком при малом cutoff", {
  m <- mkpm(c("A","B","C"), list("A-B"=0.002))
  expect_length(bgmyc.point(m, 0.001), 2)   # {A,B} и {C}
  expect_length(bgmyc.point(m, 0.01),  3)   # мостик отсечён
})

test_that("ответ зависит от cutoff на одной и той же матрице", {
  m <- mkpm(c("A","B","C"), list("A-B"=0.9, "B-C"=0.9))
  expect_length(bgmyc.point(m, 0.5),  1)
  expect_length(bgmyc.point(m, 0.95), 3)
})

test_that("перекрывающиеся кластеры сливаются", {
  m <- mkpm(c("A","B","C"), list("A-C"=0.9, "B-C"=0.9))
  res <- suppressMessages(suppressWarnings(bgmyc.point(m, 0.5)))
  expect_length(res, 1); expect_setequal(res[[1]], c("A","B","C"))
})

test_that("один кончик обрабатывается без ошибки", {
  expect_length(bgmyc.point(mkpm("A"), 0.5), 1)
})

test_that("Q5: мульти-присоединения дают одно предупреждение и одно message", {
  labs <- c("A", "B", "C", "D")
  m <- diag(4); dimnames(m) <- list(labs, labs)
  for (p in list(c("A","C"), c("B","C"), c("A","D"), c("B","D")))
    m[p[1], p[2]] <- m[p[2], p[1]] <- 0.9
  class(m) <- "bgmycprobmat"
  nw <- 0L; nm <- 0L
  res <- withCallingHandlers(
    withCallingHandlers(bgmyc.point(m, 0.5),
                        message = function(mm){ nm <<- nm + 1L; invokeRestart("muffleMessage") }),
    warning = function(ww){ nw <<- nw + 1L; invokeRestart("muffleWarning") })
  expect_equal(nw, 1L)                 # старый код дал бы 2
  expect_equal(nm, 1L)
  expect_length(res, 1L)
  expect_setequal(res[[1]], labs)
})
