test_that("gw_knn_lag takes one source per group, respects the cap, the year and the own group", {
  src <- data.frame(x = c(1, 2, 3, 10, 11, 2), y = 0, z = c(1, 2, 3, 10, 11, 100),
                    farm = c("a", "a", "b", "c", "d", "e"), year = c(1, 1, 1, 1, 1, 2))
  tgt <- data.frame(id = "t1", x = 0, y = 0, farm = "z", year = 1)
  r <- gw_knn_lag(src, tgt, "z", k = 2, group = "farm", target_group = "farm", by = "year")
  expect_equal(r$n_nb, 2L)
  expect_equal(r$z_nb, mean(c(1, 3)))          # nearest of farm a (x=1), then farm b (x=3)
  r2 <- gw_knn_lag(src, tgt, "z", k = 5, group = "farm", by = "year", max_dist = 5)
  expect_equal(r2$n_nb, 2L)                    # farms c, d beyond 5; farm e another year
  tgt2 <- data.frame(id = "t2", x = 0, y = 0, farm = "a", year = 1)
  r3 <- gw_knn_lag(src, tgt2, "z", k = 1, group = "farm", target_group = "farm", by = "year")
  expect_equal(r3$z_nb, 3)                     # own farm a excluded
})

test_that("gw_knn_lag kernel and kriging weights give sensible means", {
  set.seed(1)
  src <- data.frame(x = runif(200, 0, 1000), y = runif(200, 0, 1000))
  src$z <- src$x / 100 + rnorm(200, 0, 0.1); src$farm <- seq_len(200)
  tgt <- data.frame(id = 1:20, x = runif(20, 100, 900), y = runif(20, 100, 900))
  e <- gw_knn_lag(src, tgt, "z", k = 5, group = "farm")
  b <- gw_knn_lag(src, tgt, "z", k = 5, group = "farm", weights = "bisquare")
  expect_true(all(abs(e$z_nb - tgt$x / 100) < 1.5))
  expect_true(all(abs(b$z_nb - tgt$x / 100) < 1.5))
  skip_if_not_installed("gstat")
  m <- gstat::vgm(psill = 5, model = "Sph", range = 800, nugget = 0.01)
  k <- gw_knn_lag(src, tgt, "z", k = 5, group = "farm", weights = "kriging", variogram = m)
  expect_true(all(abs(k$z_nb - tgt$x / 100) < 1.5))
  nb <- gw_knn_lag(src, tgt[1, ], "z", k = 5, group = "farm", return_neighbours = TRUE)
  expect_equal(nrow(nb$neighbours), 5L)
})

test_that("gw_variogram_range returns a positive range", {
  skip_if_not_installed("gstat")
  set.seed(2)
  d <- data.frame(x = runif(600, 0, 50000), y = runif(600, 0, 50000))
  d$z <- sin(d$x / 8000) + cos(d$y / 8000) + rnorm(600, 0, 0.1)
  r <- gw_variogram_range(d, "z", cutoff = 40000)
  expect_true(nrow(r$ranges) == 1 && r$ranges$range > 0)
})
