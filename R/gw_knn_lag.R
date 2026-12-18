# ============================================================
# Nearest-neighbour lag with a distinct-group rule and a distance cap
# ============================================================
# gw_knn_lag()          - for every target point, the mean of one or more value
#                         columns over its k nearest SOURCE points, taking at most
#                         one source per group (e.g. one field per farm), within a
#                         distance cap and, optionally, within the same `by` cell
#                         (e.g. the same year). Weights: equal, bisquare, gaussian
#                         or ordinary-kriging (from a fitted variogram).
# gw_variogram_range()  - the distance at which a fitted variogram reaches a given
#                         share of its sill, by group (e.g. by state): a data-driven
#                         cap for gw_knn_lag().
#
# Unlike estimate_gwlag(), which forms a dense source x target distance matrix
# through GWmodel, gw_knn_lag() uses a k-d tree (RANN::nn2) and so scales to
# millions of points. Coordinates must be planar (e.g. EPSG:5070 metres) so that
# the cap and the kernels are in distance units.
# ============================================================

utils::globalVariables(c(".tid", ".sid", ".d", ".g", ".rank", ".w", ".by"))

#' Nearest-neighbour lag with a distinct-group rule and a distance cap
#'
#' For every target point, finds its `k` nearest source points subject to three
#' rules, then averages the source values:
#' \itemize{
#'   \item at most one source per `group` (the nearest one), so that one large
#'     neighbour cannot fill all `k` places;
#'   \item sources in the target's own group (`target_group`) are excluded;
#'   \item only sources within `max_dist`, and in the same `by` cell, count.
#' }
#'
#' @param sources A data frame of source points with `coords`, `value_cols`,
#'   and optionally `group` and `by` columns.
#' @param targets A data frame of target points with `coords`, an id column
#'   `target_id`, and optionally `target_group` and `by` columns.
#' @param value_cols Character vector of numeric source columns to average.
#' @param k Number of neighbours (distinct groups). Default 5.
#' @param coords Length-2 character vector of planar coordinate columns
#'   (same names in `sources` and `targets`). Default `c("x", "y")`.
#' @param target_id Name of the target id column. Default `"id"`.
#' @param group Optional source column naming the group (e.g. farm); at most one
#'   source per group is used, the nearest.
#' @param target_group Optional target column holding the target's own group;
#'   sources of that group are excluded.
#' @param by Optional character vector of columns present in both tables;
#'   neighbours are searched only within equal values (e.g. `"year"`).
#' @param max_dist Distance cap in coordinate units, a single number or the name
#'   of a numeric target column holding a cap per target. Default `Inf`.
#' @param weights One of `"equal"` (plain mean), `"bisquare"`, `"gaussian"`
#'   (kernel weights with bandwidth = distance to the k-th neighbour, or
#'   `max_dist` when finite), or `"kriging"` (ordinary-kriging weights from
#'   `variogram`; requires \pkg{gstat}).
#' @param variogram For `weights = "kriging"`: a \pkg{gstat} variogram model
#'   (`vgm` object), or a named list of them keyed by the values of `variogram_by`.
#' @param variogram_by Optional target column selecting the variogram model.
#' @param search_k Initial candidate pool per target before the group rule
#'   (doubled until `k` distinct groups are found or the pool is exhausted).
#'   Default `20 * k`.
#' @param return_neighbours Logical; also return the neighbour table.
#'
#' @return A `data.table` with `target_id`, `n_nb` (neighbours used), `dist_mean`,
#'   `dist_max`, and `<value_col>_nb` for each value column. With
#'   `return_neighbours = TRUE`, a list of that table and the long neighbour table
#'   (`target_id`, source row, group, distance, weight).
#' @export
gw_knn_lag <- function(sources, targets, value_cols, k = 5L, coords = c("x", "y"),
                       target_id = "id", group = NULL, target_group = NULL, by = NULL,
                       max_dist = Inf, weights = c("equal", "bisquare", "gaussian", "kriging"),
                       variogram = NULL, variogram_by = NULL, search_k = 20L * k,
                       return_neighbours = FALSE) {
  if (!requireNamespace("RANN", quietly = TRUE)) stop("Package 'RANN' is required for gw_knn_lag().")
  weights <- match.arg(weights)
  if (weights == "kriging" && !requireNamespace("gstat", quietly = TRUE))
    stop("weights = 'kriging' needs the 'gstat' package.")
  S <- data.table::as.data.table(sources); Tt <- data.table::as.data.table(targets)
  need_s <- c(coords, value_cols, group, by); need_t <- c(coords, target_id, target_group, by)
  ms <- setdiff(need_s, names(S)); mt <- setdiff(need_t, names(Tt))
  if (length(ms)) stop("sources lack: ", paste(ms, collapse = ", "))
  if (length(mt)) stop("targets lack: ", paste(mt, collapse = ", "))
  S[, .sid := .I]; Tt[, .tid := .I]
  S[, .g := if (is.null(group)) as.character(.sid) else as.character(get(group))]
  cap_t <- if (is.character(max_dist)) as.numeric(Tt[[max_dist]]) else rep(as.numeric(max_dist), nrow(Tt))
  key_of <- function(D) if (is.null(by)) rep("all", nrow(D)) else do.call(paste, c(as.list(D[, by, with = FALSE]), sep = "|"))
  S[, .by := key_of(S)]; Tt[, .by := key_of(Tt)]
  own <- if (is.null(target_group)) rep(NA_character_, nrow(Tt)) else as.character(Tt[[target_group]])

  nb_all <- list()
  for (b in unique(Tt$.by)) {
    ti <- Tt[.by == b, .tid]; si <- S[.by == b, .sid]
    if (!length(si)) next
    sxy <- as.matrix(S[si, coords, with = FALSE]); txy <- as.matrix(Tt[ti, coords, with = FALSE])
    todo <- seq_along(ti); kk <- min(search_k, length(si)); got <- vector("list", length(ti))
    repeat {
      nn <- RANN::nn2(sxy, txy[todo, , drop = FALSE], k = kk)
      for (j in seq_along(todo)) {
        r <- todo[j]; t <- ti[r]
        d <- nn$nn.dists[j, ]; s <- si[nn$nn.idx[j, ]]
        keep <- d <= cap_t[t]
        if (!is.na(own[t])) keep <- keep & S$.g[s] != own[t]
        s <- s[keep]; d <- d[keep]
        first <- !duplicated(S$.g[s])                       # nearest source of each group
        s <- s[first][seq_len(min(k, sum(first)))]; d <- d[first][seq_len(min(k, sum(first)))]
        got[[r]] <- list(s = s, d = d, exhausted = length(s) == k || kk >= length(si) ||
                           (length(nn$nn.dists[j, ]) && max(nn$nn.dists[j, ]) > cap_t[t]))
      }
      todo <- which(!vapply(got, function(z) isTRUE(z$exhausted), logical(1)))
      if (!length(todo) || kk >= length(si)) break
      kk <- min(kk * 2L, length(si))
    }
    nb_all[[b]] <- data.table::rbindlist(lapply(seq_along(ti), function(r)
      if (length(got[[r]]$s)) data.table::data.table(.tid = ti[r], .sid = got[[r]]$s, .d = got[[r]]$d)))
  }
  nb <- data.table::rbindlist(nb_all)
  base <- data.table::data.table(.tid = Tt$.tid)
  if (!nrow(nb)) {
    out <- base[, .(n_nb = 0L, dist_mean = NA_real_, dist_max = NA_real_)]
    for (v in value_cols) out[, (paste0(v, "_nb")) := NA_real_]
    out[, (target_id) := Tt[[target_id]]]; data.table::setcolorder(out, target_id)
    return(if (return_neighbours) list(lag = out[], neighbours = nb) else out[])
  }
  nb[, .g := S$.g[.sid]]
  # weights
  if (weights == "equal") nb[, .w := 1]
  if (weights %in% c("bisquare", "gaussian")) {
    nb[, .h := if (is.finite(cap_t[.tid[1]])) cap_t[.tid[1]] else max(.d) + 1e-9, by = .tid]
    if (weights == "bisquare") nb[, .w := pmax(1 - (.d / .h)^2, 0)^2] else nb[, .w := exp(-0.5 * (.d / .h)^2)]
    nb[, .h := NULL]
  }
  if (weights == "kriging") {
    mod_for <- function(t) {
      if (inherits(variogram, "variogramModel")) return(variogram)
      key <- as.character(Tt[[variogram_by]][t]); variogram[[key]]
    }
    nb[, .w := {
      m <- mod_for(.tid[1]); n <- .N
      if (n == 1L || is.null(m)) rep(1 / n, n) else {
        sx <- as.matrix(S[.sid, coords, with = FALSE]); tx <- as.matrix(Tt[.tid[1], coords, with = FALSE])
        G  <- matrix(gstat::variogramLine(m, dist_vector = as.numeric(as.matrix(stats::dist(sx))))$gamma, n, n)
        g0 <- gstat::variogramLine(m, dist_vector = .d)$gamma
        A  <- rbind(cbind(G, 1), c(rep(1, n), 0)); lam <- tryCatch(solve(A, c(g0, 1))[seq_len(n)],
                                                                   error = function(e) rep(1 / n, n))
        lam
      }
    }, by = .tid]
  }
  vals <- as.matrix(S[nb$.sid, value_cols, with = FALSE]); storage.mode(vals) <- "double"
  agg <- nb[, .(n_nb = .N, dist_mean = mean(.d), dist_max = max(.d)), by = .tid]
  for (i in seq_along(value_cols)) {
    vi <- vals[, i]; ok <- is.finite(vi) & is.finite(nb$.w)
    a <- data.table::data.table(.tid = nb$.tid[ok], n = nb$.w[ok] * vi[ok], d = nb$.w[ok])[
      , .(val = if (sum(d) != 0) sum(n) / sum(d) else NA_real_), by = .tid]
    agg[a, (paste0(value_cols[i], "_nb")) := i.val, on = ".tid"]
    if (!paste0(value_cols[i], "_nb") %in% names(agg)) agg[, (paste0(value_cols[i], "_nb")) := NA_real_]
  }
  out <- agg[base, on = ".tid"]
  out[is.na(n_nb), n_nb := 0L]
  out[, (target_id) := Tt[[target_id]][.tid]]
  out[, .tid := NULL]
  data.table::setcolorder(out, target_id)
  if (return_neighbours) {
    nbo <- nb[, .(target = Tt[[target_id]][.tid], source_row = .sid, group = .g, dist = .d, weight = .w)]
    data.table::setnames(nbo, "target", target_id)
    return(list(lag = out[], neighbours = nbo[]))
  }
  out[]
}

#' Variogram range by group
#'
#' Fits an empirical and a model variogram of one value column, separately for
#' each group (e.g. state), and returns the distance at which the fitted model
#' reaches `share` of its sill (nugget plus partial sill): a data-driven distance
#' beyond which values are nearly unrelated. Requires \pkg{gstat}.
#'
#' @param data Data frame of points with planar `coords`, `value_col` and `group`.
#' @param value_col Numeric column to model.
#' @param coords Planar coordinate columns. Default `c("x", "y")`.
#' @param group Optional grouping column (one variogram per group).
#' @param n_max Points sampled per group for fitting. Default 5000.
#' @param cutoff Largest lag distance considered, in coordinate units. Default 100000.
#' @param width Lag width. Default `cutoff / 25`.
#' @param models Candidate model types tried by `gstat::fit.variogram()`.
#'   Default `c("Sph", "Exp")`.
#' @param share Share of the sill that defines the range. Default 0.9.
#' @param floor,ceiling Bounds applied to the returned range. Defaults 0, Inf.
#' @return A list: `ranges` (data.table of group, range, sill, nugget, model, n,
#'   bounded range) and `models` (named list of fitted `vgm` models).
#' @export
gw_variogram_range <- function(data, value_col, coords = c("x", "y"), group = NULL,
                               n_max = 5000L, cutoff = 1e5, width = cutoff / 25,
                               models = c("Sph", "Exp"), share = 0.9,
                               floor = 0, ceiling = Inf) {
  if (!requireNamespace("gstat", quietly = TRUE) || !requireNamespace("sp", quietly = TRUE))
    stop("gw_variogram_range() needs the 'gstat' and 'sp' packages.")
  D <- data.table::as.data.table(data)
  D <- D[is.finite(get(value_col)) & is.finite(get(coords[1])) & is.finite(get(coords[2]))]
  D[, .g := if (is.null(group)) "all" else as.character(get(group))]
  res <- list(); mods <- list()
  for (g in unique(D$.g)) {
    x <- D[.g == g]; if (nrow(x) > n_max) x <- x[sample(.N, n_max)]
    if (nrow(x) < 50 || stats::var(x[[value_col]]) == 0) next
    df <- as.data.frame(x[, c(coords, value_col), with = FALSE]); names(df) <- c("x", "y", "z")
    sp::coordinates(df) <- ~ x + y
    ev <- gstat::variogram(z ~ 1, df, cutoff = cutoff, width = width)
    m0 <- gstat::vgm(psill = stats::var(df$z) * 0.8, model = models, range = cutoff / 3,
                     nugget = stats::var(df$z) * 0.2)
    fm <- tryCatch(suppressWarnings(gstat::fit.variogram(ev, m0)), error = function(e) NULL)
    if (is.null(fm) || any(!is.finite(fm$psill))) next
    sill <- sum(fm$psill); dd <- seq(0, cutoff * 3, length.out = 3000)
    gm <- gstat::variogramLine(fm, dist_vector = dd)$gamma
    r <- dd[which(gm >= share * sill)[1]]; if (is.na(r)) r <- max(dd)
    mods[[g]] <- fm
    res[[g]] <- data.table::data.table(group = g, range = r, sill = sill, nugget = fm$psill[1],
                                       model = as.character(fm$model[nrow(fm)]), n = nrow(x),
                                       range_bounded = min(max(r, floor), ceiling))
  }
  list(ranges = data.table::rbindlist(res), models = mods)
}
