# Mesh readers written for this package (no external mesh library): OBJ, STL (ASCII and
# binary) and PLY (ASCII and binary little/big endian). Polygons are fan-triangulated.
# A mesh is list(vertices = n x 3 matrix, faces = m x 3 integer matrix, 1-based).

.fan <- function(idx) if (length(idx) < 3) NULL else cbind(idx[1], idx[2:(length(idx) - 1)], idx[3:length(idx)])

read_obj <- function(path) {
  l <- readLines(path, warn = FALSE)
  v <- l[startsWith(l, "v ")]
  V <- matrix(as.numeric(unlist(lapply(strsplit(trimws(substring(v, 3)), "\\s+"), `[`, 1:3))), ncol = 3, byrow = TRUE)
  f <- l[startsWith(l, "f ")]
  nv <- nrow(V)
  tok <- strsplit(trimws(substring(f, 3)), "\\s+")
  lens <- lengths(tok)
  idx <- as.integer(sub("/.*$", "", unlist(tok))); idx[idx < 0] <- nv + 1 + idx[idx < 0]
  F <- if (all(lens == 3)) matrix(idx, ncol = 3, byrow = TRUE) else
    do.call(rbind, lapply(split(idx, rep(seq_along(lens), lens)), .fan))
  list(vertices = V, faces = F)
}

read_stl <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  head <- readBin(con, "raw", 80); n <- readBin(con, "integer", 1, size = 4, endian = "little")
  size <- file.info(path)$size
  if (length(n) && size == 84 + 50 * n) {  # binary
    V <- matrix(0, 3 * n, 3)
    for (i in seq_len(n)) {
      readBin(con, "numeric", 3, size = 4, endian = "little")
      V[(3 * i - 2):(3 * i), ] <- matrix(readBin(con, "numeric", 9, size = 4, endian = "little"), 3, byrow = TRUE)
      readBin(con, "raw", 2)
    }
  } else {
    l <- trimws(readLines(path, warn = FALSE)); l <- l[startsWith(l, "vertex")]
    V <- matrix(as.numeric(unlist(lapply(strsplit(l, "\\s+"), `[`, 2:4))), ncol = 3, byrow = TRUE)
  }
  list(vertices = V, faces = matrix(seq_len(nrow(V)), ncol = 3, byrow = TRUE))
}

read_ply <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  header <- character(0)
  repeat { ln <- readLines(con, n = 1, warn = FALSE); header <- c(header, ln); if (trimws(ln) == "end_header") break }
  fmt <- strsplit(header[startsWith(header, "format")], " ")[[1]][2]
  elems <- list(); cur <- NULL
  for (h in header) {
    p <- strsplit(trimws(h), "\\s+")[[1]]
    if (p[1] == "element") { cur <- p[2]; elems[[cur]] <- list(n = as.integer(p[3]), props = list()) }
    if (p[1] == "property") elems[[cur]]$props[[length(elems[[cur]]$props) + 1]] <- p[-1]
  }
  sizes <- c(char = 1, uchar = 1, int8 = 1, uint8 = 1, short = 2, ushort = 2, int16 = 2, uint16 = 2, int = 4, uint = 4,
             int32 = 4, uint32 = 4, float = 4, float32 = 4, double = 8, float64 = 8)
  V <- NULL; F <- NULL
  if (fmt == "ascii") {
    body <- readLines(con, warn = FALSE); pos <- 0
    for (en in names(elems)) {
      e <- elems[[en]]; rows <- body[pos + seq_len(e$n)]; pos <- pos + e$n
      if (en == "vertex") {
        nm <- vapply(e$props, function(p) p[length(p)], "")
        M <- do.call(rbind, lapply(strsplit(trimws(rows), "\\s+"), as.numeric))
        V <- M[, match(c("x", "y", "z"), nm), drop = FALSE]
      }
      if (en == "face") F <- do.call(rbind, lapply(strsplit(trimws(rows), "\\s+"), function(r) { r <- as.integer(r); .fan(r[2:(r[1] + 1)] + 1L) }))
    }
  } else {
    endian <- if (fmt == "binary_little_endian") "little" else "big"
    rest <- readBin(con, "raw", file.info(path)$size)
    pos <- 0L
    decode <- function(rawmat, type) {  # rawmat: n x size raw matrix -> numeric vector
      sz <- sizes[[type]]
      if (type %in% c("float", "float32", "double", "float64"))
        return(readBin(as.vector(t(rawmat)), "numeric", nrow(rawmat), size = sz, endian = endian))
      readBin(as.vector(t(rawmat)), "integer", nrow(rawmat), size = sz, endian = endian,
              signed = !startsWith(type, "u") || sz >= 4)
    }
    for (en in names(elems)) {
      e <- elems[[en]]
      is_list <- vapply(e$props, `[`, "", 1) == "list"
      if (!any(is_list)) {
        ty <- vapply(e$props, function(p) p[1], ""); nm <- vapply(e$props, function(p) p[2], "")
        rowb <- sum(sizes[ty]); blk <- matrix(rest[pos + seq_len(e$n * rowb)], e$n, rowb, byrow = TRUE)
        off <- c(0, cumsum(sizes[ty]))
        cols <- lapply(seq_along(ty), function(j) decode(blk[, off[j] + seq_len(sizes[[ty[j]]]), drop = FALSE], ty[j]))
        if (en == "vertex") V <- do.call(cbind, cols[match(c("x", "y", "z"), nm)])
        pos <- pos + e$n * rowb
      } else {
        # fast path: one list property with the same count on every row (e.g. all triangles)
        p <- e$props[[which(is_list)]]; cs <- sizes[[p[2]]]; is <- sizes[[p[3]]]
        pre <- sum(sizes[vapply(e$props[seq_len(which(is_list) - 1)], `[`, "", 1)])
        post <- sum(sizes[vapply(e$props[-seq_len(which(is_list))], `[`, "", 1)])
        k <- readBin(rest[pos + pre + seq_len(cs)], "integer", 1, size = cs, endian = endian, signed = cs >= 4)
        rowb <- pre + cs + k * is + post
        blk <- matrix(rest[pos + seq_len(e$n * rowb)], e$n, rowb, byrow = TRUE)
        counts <- decode(blk[, pre + seq_len(cs), drop = FALSE], p[2])
        if (all(counts == k)) {
          idx <- sapply(seq_len(k), function(j) decode(blk[, pre + cs + (j - 1) * is + seq_len(is), drop = FALSE], p[3]))
          if (en == "face") F <- do.call(rbind, lapply(seq_len(k - 2), function(j) cbind(idx[, 1], idx[, j + 1], idx[, j + 2]) + 1L))
          pos <- pos + e$n * rowb
        } else {  # mixed polygon sizes: row by row
          out <- vector("list", e$n)
          for (i in seq_len(e$n)) {
            pos <- pos + pre
            kk <- readBin(rest[pos + seq_len(cs)], "integer", 1, size = cs, endian = endian, signed = cs >= 4); pos <- pos + cs
            ii <- readBin(rest[pos + seq_len(kk * is)], "integer", kk, size = is, endian = endian, signed = TRUE); pos <- pos + kk * is + post
            out[[i]] <- .fan(ii + 1L)
          }
          if (en == "face") F <- do.call(rbind, out)
        }
      }
    }
  }
  list(vertices = V, faces = F)
}

#' Read an OBJ, STL or PLY mesh
#' @export
read_mesh <- function(path) {
  ext <- tolower(tools::file_ext(path))
  m <- switch(ext, obj = read_obj(path), stl = read_stl(path), ply = read_ply(path), stop("unsupported format: ", ext))
  storage.mode(m$faces) <- "integer"
  m
}

#' Write a mesh as OBJ (for checks and tests)
#' @export
write_obj <- function(m, path) {
  writeLines(c(sprintf("v %.10g %.10g %.10g", m$vertices[, 1], m$vertices[, 2], m$vertices[, 3]),
               sprintf("f %d %d %d", m$faces[, 1], m$faces[, 2], m$faces[, 3])), path)
  invisible(path)
}
