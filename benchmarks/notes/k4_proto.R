## K4 якорь: где 3 байта разницы между двумя сборками «до»
out <- "C:/GEN/bGMYC4/benchmarks/notes"
old <- file.path(out, "local_k4_before_601_rep.html")  # 1-я сессия (~...244)
new <- file.path(out, "local_k4_before_601.html")      # сессия драйвера (...247)
so <- file.info(old)$size; sn <- file.info(new)$size
cat("old:", so, "| new:", sn, "| diff:", sn - so, "\n")
ro <- readBin(old, "raw", n = so)
rn <- readBin(new, "raw", n = sn)
m <- min(so, sn)
dpos <- which(ro[seq_len(m)] != rn[seq_len(m)])
cat("расхождений в общей части:", length(dpos), "\n")
if (length(dpos)) {
  j <- dpos[1]
  cat("первое расхождение на байте:", j, "\n")
  cat("old:", rawToChar(ro[max(1, j-60):min(so, j+60)]), "\n")
  cat("new:", rawToChar(rn[max(1, j-60):min(sn, j+60)]), "\n")
}

