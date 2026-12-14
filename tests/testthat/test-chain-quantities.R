test_that(".partition_quantities is invariant to cluster label permutation", {
  P1 <- rbind(c(1, 1, 2, 2, 2, 3, 3, 3, 3, 4),
              c(5, 5, 5, 6, 6, 6, 7, 7, 8, 8))
  P2 <- rbind(c(9, 9, 4, 4, 4, 1, 1, 1, 1, 7),   # те же кластеры, другие метки
              c(2, 2, 2, 3, 3, 3, 9, 9, 1, 1))
  focal <- c(1, 4); pa <- c(1, 3); pb <- c(2, 6)
  expect_equal(bGMYC4:::.partition_quantities(P1, focal, pa, pb),
               bGMYC4:::.partition_quantities(P2, focal, pa, pb))
})

test_that(".partition_quantities computes sizes/singletons/conspecificity", {
  P <- rbind(c(1, 1, 2, 2, 2, 3, 3, 3, 3, 4))
  Q <- bGMYC4:::.partition_quantities(P, focal_idx = c(1, 6),
                                      pair_a = c(1, 3), pair_b = c(2, 6))
  expect_equal(unname(Q[1, "size_1"]), 2)          # тип 1 в кластере {1,2}
  expect_equal(unname(Q[1, "size_2"]), 4)          # тип 6 в кластере {6,7,8,9}
  expect_equal(unname(Q[1, "singleton_1"]), 0)
  expect_equal(unname(Q[1, "cspec_1"]), 1)         # типы 1 и 2 вместе
  expect_equal(unname(Q[1, "cspec_2"]), 0)         # типы 3 и 6 врозь
})

test_that(".chain_quantities extracts correct per-chain quantities", {
  skip_if_not_installed("posterior")
  set.seed(123); data(east10)
  ch <- suppressMessages(bgmyc.chains(east10[[1]], mcmc = 100, burnin = 10,
                                      thinning = 10, nchains = 2, seed = 42))
  focal <- ch$chains[[1]]$tree$tip.label[c(1, 5)]
  q <- bGMYC4:::.chain_quantities(ch, focal_tips = focal)
  expect_length(q, 2)
  expect_true(all(c("threshold", "logpost",
                    paste0("size_", focal[1]), paste0("singleton_", focal[1]),
                    paste0("size_", focal[2]), paste0("singleton_", focal[2]))
                  %in% colnames(q[[1]])))
  expect_equal(q[[1]][, "threshold"], ch$chains[[1]]$par[, 3])
  expect_equal(q[[1]][, "logpost"],   ch$chains[[1]]$par[, 4])
  # сверка размера кластера против ручного счёта из bgmyc.partitions
  p <- bgmyc.partitions(ch$chains[[1]])
  part <- p$partitions[p$sample_index[1], ]
  fi1 <- match(focal[1], p$tips)
  expect_equal(unname(q[[1]][1, paste0("size_", focal[1])]), sum(part == part[fi1]))
})
