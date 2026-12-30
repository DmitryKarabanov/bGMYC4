test_that("PNG palette extraction matches the historical color vectors", {
  expected <- list(
    green   = c("#F7FCF5", "#E5F5E0", "#C7E9C0", "#A1D99B",
                "#74C476", "#41AB5D", "#238B45", "#005A32"),
    viridis = c("#440154", "#31688E", "#35B779", "#FDE725"),
    RdYlBu  = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
    warm    = c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C",
                "#FD8D3C", "#FC4E2A", "#E31A1C"))
  for (pal in names(expected)) {
    got <- vapply(bGMYC4:::.viz_palette(pal), function(z) z[[2]], character(1))
    expect_identical(got, expected[[pal]])
  }
})

test_that("unknown palette raises a clear error", {
  expect_error(bGMYC4:::.viz_palette("bogus"), "Unknown palette")
})
