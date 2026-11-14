test_that(".knn_ids always breaks distance ties with the kd-tree of dbscan", {
  xy <- as.matrix(expand.grid(x = 1:6, y = 1:6))       # a regular grid: most distances are ties
  nn <- .knn_ids(xy, 4)$nn
  expect_equal(unname(nn), unname(dbscan::kNN(xy, 4)$id))
  # the search without the kd-tree picks other neighbours among the ties
  plain <- spdep::knearneigh(xy, 4, use_kd_tree = FALSE)$nn
  expect_false(identical(apply(nn, 1, sort), apply(plain, 1, sort)))
})

test_that(".distance_band returns the pairs in the distance class, from the kd-tree", {
  xy <- as.matrix(expand.grid(x = 1:6, y = 1:6))
  nb <- suppressWarnings(.distance_band(xy, 1, 2))
  D <- as.matrix(stats::dist(xy))
  for (i in c(1, 15, 36)) expect_equal(as.integer(nb[[i]]), unname(which(D[i, ] > 1 & D[i, ] <= 2)))
  ref <- suppressWarnings(spdep::dnearneigh(xy, 1, 2, bounds = c("GT", "LE"), use_kd_tree = TRUE))
  expect_equal(lapply(nb, as.integer), lapply(ref, as.integer))
})
