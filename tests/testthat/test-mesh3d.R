icosphere <- function(sub = 4, r = 10) {
  t <- (1 + sqrt(5)) / 2
  V <- rbind(c(-1, t, 0), c(1, t, 0), c(-1, -t, 0), c(1, -t, 0), c(0, -1, t), c(0, 1, t), c(0, -1, -t), c(0, 1, -t),
             c(t, 0, -1), c(t, 0, 1), c(-t, 0, -1), c(-t, 0, 1))
  F <- rbind(c(1, 12, 6), c(1, 6, 2), c(1, 2, 8), c(1, 8, 11), c(1, 11, 12), c(2, 6, 10), c(6, 12, 5), c(12, 11, 3),
             c(11, 8, 7), c(8, 2, 9), c(4, 10, 5), c(4, 5, 3), c(4, 3, 7), c(4, 7, 9), c(4, 9, 10), c(5, 10, 6),
             c(3, 5, 12), c(7, 3, 11), c(9, 7, 8), c(10, 9, 2))
  V <- V / sqrt(rowSums(V^2))
  for (s in seq_len(sub)) {
    cache <- list(); NF <- NULL
    mid <- function(a, b) { k <- paste(min(a, b), max(a, b)); if (!is.null(cache[[k]])) return(cache[[k]])
      p <- (V[a, ] + V[b, ]) / 2; V <<- rbind(V, p / sqrt(sum(p^2))); cache[[k]] <<- nrow(V); nrow(V) }
    for (i in seq_len(nrow(F))) { a <- F[i, 1]; b <- F[i, 2]; c <- F[i, 3]
      ab <- mid(a, b); bc <- mid(b, c); ca <- mid(c, a)
      NF <- rbind(NF, c(a, ab, ca), c(b, bc, ab), c(c, ca, bc), c(ab, bc, ca)) }
    F <- NF
  }
  list(vertices = V * r, faces = F)
}

test_that("closed sphere", {
  p <- tempfile(fileext = ".obj"); write_obj(icosphere(), p)
  r <- mesh_metrics(p)
  expect_true(r$watertight); expect_equal(r$volume_method, "closed mesh")
  expect_equal(r$volume, 4 / 3 * pi * 1000, tolerance = 0.01)
  expect_equal(r$length_obb, 20, tolerance = 0.02)
})

test_that("open cup is capped and loose fragment dropped", {
  s <- icosphere()
  cz <- (s$vertices[s$faces[, 1], 3] + s$vertices[s$faces[, 2], 3] + s$vertices[s$faces[, 3], 3]) / 3
  cup <- list(vertices = s$vertices, faces = s$faces[cz < 0, ])
  box <- list(vertices = as.matrix(expand.grid(c(0, .5), c(0, .5), c(0, .5))) + matrix(c(30, 0, 0), 8, 3, byrow = TRUE),
              faces = rbind(c(1, 3, 2), c(2, 3, 4), c(5, 6, 7), c(6, 8, 7), c(1, 2, 5), c(2, 6, 5), c(3, 7, 4), c(4, 7, 8),
                            c(1, 5, 3), c(3, 5, 7), c(2, 4, 6), c(4, 8, 6)))
  m <- list(vertices = rbind(cup$vertices, box$vertices), faces = rbind(cup$faces, box$faces + nrow(cup$vertices)))
  p <- tempfile(fileext = ".obj"); write_obj(m, p)
  r <- mesh_metrics(p)
  expect_equal(r$fragments_raw, 2); expect_equal(r$open_boundaries, 1)
  expect_match(r$volume_method, "capped")
  expect_equal(r$volume, 2 / 3 * pi * 1000, tolerance = 0.05)
})

test_that("STL and PLY readers agree with OBJ", {
  s <- icosphere(2)
  ply <- tempfile(fileext = ".ply")
  writeLines(c("ply", "format ascii 1.0", sprintf("element vertex %d", nrow(s$vertices)), "property float x", "property float y",
               "property float z", sprintf("element face %d", nrow(s$faces)), "property list uchar int vertex_indices", "end_header",
               sprintf("%.8f %.8f %.8f", s$vertices[, 1], s$vertices[, 2], s$vertices[, 3]),
               sprintf("3 %d %d %d", s$faces[, 1] - 1, s$faces[, 2] - 1, s$faces[, 3] - 1)), ply)
  stl <- tempfile(fileext = ".stl")
  tri <- unlist(lapply(seq_len(nrow(s$faces)), function(i) c("facet normal 0 0 0", "outer loop",
    sprintf("vertex %.8f %.8f %.8f", s$vertices[s$faces[i, ], 1], s$vertices[s$faces[i, ], 2], s$vertices[s$faces[i, ], 3]), "endloop", "endfacet")))
  writeLines(c("solid t", tri, "endsolid t"), stl)
  a <- mesh_metrics(ply); b <- mesh_metrics(stl)
  expect_equal(a$volume, b$volume, tolerance = 1e-6); expect_true(b$watertight)
})

test_that("repeatability", {
  df <- data.frame(specimen = c("a", "a", "b", "b", "c"), length_obb = c(10, 10.2, 20, 19.8, 30),
                   width_obb = 1, height_obb = 1, surface_area = 1, volume = 1)
  r <- repeatability(df)
  expect_equal(r$TEM[r$variable == "length_obb"], sqrt(0.04 / 2))
})
