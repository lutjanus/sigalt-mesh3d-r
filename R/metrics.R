# Morphometrics from 3D meshes, same steps as the Python version (trimesh):
# merge duplicate vertices, drop small loose fragments, oriented and axis-aligned bounding
# boxes, surface area, open boundaries and volume (closed mesh; small triangular/quad holes
# filled; else largest opening capped and flagged), plus convex-hull volume as an upper bound.

#' Merge vertices at the same position (rounded to 8 decimals) and drop degenerate faces
#' @export
merge_vertices <- function(m, digits = 8) {
  r <- round(m$vertices, digits)
  key <- paste(r[, 1], r[, 2], r[, 3], sep = ",")
  u <- !duplicated(key); id <- match(key, key[u])
  F <- matrix(id[m$faces], ncol = 3)
  F <- F[F[, 1] != F[, 2] & F[, 2] != F[, 3] & F[, 1] != F[, 3], , drop = FALSE]
  lo <- pmin(F[, 1], F[, 2], F[, 3]); hi <- pmax(F[, 1], F[, 2], F[, 3]); md <- rowSums(F) - lo - hi
  F <- F[!duplicated(paste(lo, md, hi)), , drop = FALSE]
  list(vertices = m$vertices[u, , drop = FALSE], faces = F)
}

#' @export
face_areas <- function(m) {
  a <- m$vertices[m$faces[, 1], ]; b <- m$vertices[m$faces[, 2], ]; c <- m$vertices[m$faces[, 3], ]
  u <- b - a; v <- c - a
  0.5 * sqrt((u[, 2] * v[, 3] - u[, 3] * v[, 2])^2 + (u[, 3] * v[, 1] - u[, 1] * v[, 3])^2 + (u[, 1] * v[, 2] - u[, 2] * v[, 1])^2)
}

.components <- function(n, edges) {
  parent <- seq_len(n)
  find <- function(i) { while (parent[i] != i) { parent[i] <<- parent[parent[i]]; i <- parent[i] }; i }
  for (k in seq_len(nrow(edges))) { a <- find(edges[k, 1]); b <- find(edges[k, 2]); if (a != b) parent[a] <- b }
  vapply(seq_len(n), find, 1L)
}

#' Keep connected parts whose area share is >= min_fragment
#' @export
drop_fragments <- function(m, min_fragment = 0.01) {
  comp <- .components(nrow(m$vertices), rbind(m$faces[, 1:2], m$faces[, 2:3]))
  fc <- comp[m$faces[, 1]]; fa <- face_areas(m)
  share <- tapply(fa, fc, sum) / sum(fa)
  keep <- fc %in% as.integer(names(share)[share >= min_fragment])
  F <- m$faces[keep, , drop = FALSE]; used <- sort(unique(as.vector(F)))
  list(mesh = list(vertices = m$vertices[used, , drop = FALSE], faces = matrix(match(F, used), ncol = 3)),
       fragments_raw = length(share), removed_area_share = 1 - sum(fa[keep]) / sum(fa))
}

.directed_edges <- function(F) rbind(F[, 1:2], F[, 2:3], F[, c(3, 1)])

#' Boundary loops as lists of vertex indices following the face orientation
#' @export
boundary_loops <- function(m) {
  E <- .directed_edges(m$faces)
  k <- paste(pmin(E[, 1], E[, 2]), pmax(E[, 1], E[, 2]))
  b <- E[!(k %in% k[duplicated(k)]), , drop = FALSE]
  if (!nrow(b)) return(list())
  nxt <- stats::setNames(b[, 2], b[, 1]); used <- rep(FALSE, nrow(b)); names(used) <- b[, 1]
  loops <- list()
  for (s in b[, 1]) {
    if (used[as.character(s)]) next
    loop <- s; cur <- s; used[as.character(s)] <- TRUE
    repeat { cur <- nxt[as.character(cur)]; if (is.na(cur) || cur == s) break
             if (used[as.character(cur)]) break; used[as.character(cur)] <- TRUE; loop <- c(loop, cur) }
    loops[[length(loops) + 1]] <- unname(loop)
  }
  loops
}

#' @export
is_watertight <- function(m) {
  E <- .directed_edges(m$faces)
  k <- paste(pmin(E[, 1], E[, 2]), pmax(E[, 1], E[, 2]))
  all(table(k) == 2)
}

#' Signed-tetrahedron volume (absolute value)
#' @export
mesh_volume <- function(m) {
  a <- m$vertices[m$faces[, 1], ]; b <- m$vertices[m$faces[, 2], ]; c <- m$vertices[m$faces[, 3], ]
  abs(sum(a[, 1] * (b[, 2] * c[, 3] - b[, 3] * c[, 2]) - a[, 2] * (b[, 1] * c[, 3] - b[, 3] * c[, 1]) +
            a[, 3] * (b[, 1] * c[, 2] - b[, 2] * c[, 1])) / 6)
}

.cap <- function(m, loop) {
  if (length(loop) == 3) return(list(vertices = m$vertices, faces = rbind(m$faces, rev(loop))))
  if (length(loop) == 4) return(list(vertices = m$vertices, faces = rbind(m$faces, rev(loop[1:3]), rev(loop[c(1, 3, 4)]))))
  V <- rbind(m$vertices, colMeans(m$vertices[loop, ])); c <- nrow(V)
  n <- length(loop)
  list(vertices = V, faces = rbind(m$faces, cbind(c, loop[c(2:n, 1)], loop)))
}

#' Minimum-volume oriented bounding box extents: every convex-hull face normal is tried as one
#' box axis, with a rotating-calipers minimum-area rectangle in the orthogonal plane
#' @export
obb_extents <- function(V) {
  H <- geometry::convhulln(V)
  P <- V[unique(as.vector(H)), , drop = FALSE]
  a <- V[H[, 1], ]; b <- V[H[, 2], ]; c <- V[H[, 3], ]
  n <- cbind((b - a)[, 2] * (c - a)[, 3] - (b - a)[, 3] * (c - a)[, 2], (b - a)[, 3] * (c - a)[, 1] - (b - a)[, 1] * (c - a)[, 3],
             (b - a)[, 1] * (c - a)[, 2] - (b - a)[, 2] * (c - a)[, 1])
  n <- n / sqrt(rowSums(n^2)); n <- n[stats::complete.cases(n), , drop = FALSE]
  best <- c(Inf, NA, NA, NA)
  for (i in seq_len(nrow(n))) {
    z <- n[i, ]; tmp <- if (abs(z[1]) < 0.9) c(1, 0, 0) else c(0, 1, 0)
    x <- tmp - sum(tmp * z) * z; x <- x / sqrt(sum(x^2)); y <- c(z[2] * x[3] - z[3] * x[2], z[3] * x[1] - z[1] * x[3], z[1] * x[2] - z[2] * x[1])
    h <- diff(range(P %*% z)); Q <- cbind(P %*% x, P %*% y)
    hull2 <- Q[grDevices::chull(Q), , drop = FALSE]
    e <- rbind(hull2[-1, , drop = FALSE], hull2[1, ]) - hull2
    for (j in seq_len(nrow(e))) {
      d <- e[j, ] / sqrt(sum(e[j, ]^2)); if (!all(is.finite(d))) next
      u <- hull2 %*% d; w <- hull2 %*% c(-d[2], d[1])
      ex <- c(diff(range(u)), diff(range(w)))
      if (prod(ex) * h < best[1]) best <- c(prod(ex) * h, ex, h)
    }
  }
  sort(best[2:4], decreasing = TRUE)
}

#' All metrics of one mesh file
#' @export
mesh_metrics <- function(path, min_fragment = 0.01) {
  m <- merge_vertices(read_mesh(path))
  fr <- drop_fragments(m, min_fragment); m <- fr$mesh
  aabb <- sort(apply(m$vertices, 2, function(v) diff(range(v))), decreasing = TRUE)
  obb <- obb_extents(m$vertices)
  loops <- boundary_loops(m)
  r <- list(file = basename(path), fragments_raw = fr$fragments_raw, fragments_removed_area_share = fr$removed_area_share,
            vertices = nrow(m$vertices), faces = nrow(m$faces), length_obb = obb[1], width_obb = obb[2], height_obb = obb[3],
            length_aabb = aabb[1], width_aabb = aabb[2], height_aabb = aabb[3], surface_area = sum(face_areas(m)),
            open_boundaries = length(loops), watertight = is_watertight(m),
            convex_hull_volume = geometry::convhulln(m$vertices, options = "FA")$vol)
  if (r$watertight) { r$volume <- mesh_volume(m); r$volume_method <- "closed mesh"; return(r) }
  small <- Filter(function(l) length(l) <= 4, loops)
  f <- m; for (l in small) f <- .cap(f, l)
  if (is_watertight(f)) { r$volume <- mesh_volume(f); r$volume_method <- "small holes filled"; return(r) }
  rest <- boundary_loops(f)
  if (length(rest)) {
    len <- vapply(rest, function(l) { p <- f$vertices[c(l, l[1]), ]; sum(sqrt(rowSums(diff(p)^2))) }, 1)
    capped <- .cap(f, rest[[which.max(len)]])
    if (is_watertight(capped)) { r$volume <- mesh_volume(capped); r$volume_method <- "largest opening capped (check)"; return(r) }
  }
  r$volume <- NA; r$volume_method <- "open mesh: volume not computed"
  r
}

#' Technical error of measurement (TEM) and relative TEM (%) from repeated scans
#' @export
repeatability <- function(df, specimen_col = "specimen",
                          cols = c("length_obb", "width_obb", "height_obb", "surface_area", "volume")) {
  rows <- lapply(cols, function(c) {
    g <- df[[specimen_col]]; x <- df[[c]]
    ss <- sum((x - stats::ave(x, g))^2); dof <- sum(pmax(table(g) - 1, 0))
    if (dof == 0) return(NULL)
    tem <- sqrt(ss / dof)
    data.frame(variable = c, TEM = tem, relative_TEM_pct = 100 * tem / mean(x), specimens_with_repeats = sum(table(g) > 1))
  })
  do.call(rbind, rows)
}

#' Metrics for every mesh in a folder (optionally with a file -> specimen table)
#' @export
mesh_batch <- function(source, out = "mesh_metrics.csv", specimens = NULL, min_fragment = 0.01, units = "mm") {
  files <- if (dir.exists(source)) list.files(source, "\\.(obj|ply|stl)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE) else source
  rows <- lapply(files, function(f) tryCatch(as.data.frame(mesh_metrics(f, min_fragment)),
                                             error = function(e) { message(basename(f), ": ERROR ", conditionMessage(e)); NULL }))
  df <- do.call(rbind, rows); df <- cbind(df[1], units = units, df[-1])
  if (!is.null(specimens)) {
    df <- merge(df, utils::read.csv(specimens), by = "file", all.x = TRUE)
    utils::write.csv(repeatability(df[!is.na(df$specimen), ]), sub("\\.csv$", "_repeatability.csv", out), row.names = FALSE)
  }
  utils::write.csv(df, out, row.names = FALSE)
  df
}
