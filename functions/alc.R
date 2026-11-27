## alc.R -- active learning for the Matern GP part of the models (stage 7, R/7_design/):
## posterior covariance of the latent field b(s), the ALC criterion with three weightings, greedy
## batch selection, and the reference strategies (ALM, random, maximin). Pure R (base + stats).
##
## Model, as everywhere in the pipeline:
##   y_i = F(x_i) + b(s_i) + eps_i,   b ~ GP(0, sigma2 * R_nu(d / rho)),   eps ~ N(0, tau2)
## With the trees F fixed, the posterior of b given the n observations at S is Gaussian with
##   k_n(a, c) = k(a, c) - k(a, S) (K_SS + tau2 I)^-1 k(S, c),          k = sigma2 * R_nu
## which depends on the LOCATIONS only, not on the measured values. So the effect of a future
## sample at s on the whole map is known before its assay exists (Cohn 1996; Seo et al. 2000;
## Gramacy 2020, ch. 6):
##   ALC_w(s) = sum_g w(g) * k_n(g, s)^2 / (k_n(s, s) + tau2)      g over the prediction grid
## = the reduction of the w-weighted integrated latent variance when s is sampled. Weights:
##   map    w = 1                                 a better map everywhere (IMSE / ALC)
##   cut    w = Phi(-|mu(g) - c| / sd(g))         cells whose side of the cutoff c is uncertain
##   rich   w = Phi((mu(g) - c) / sd(g))          cells probably above c (where the ore is)
## mu, sd = latent mean / SD of the current model (log10 scale), c = the cutoff (log10).
## Greedy batch: the chosen point is added as a pseudo-observation (its value is not needed):
##   k_{n+1}(a, c) = k_n(a, c) - k_n(a, s1) k_n(c, s1) / (k_n(s1, s1) + tau2)
## implemented by refactorising with S u {s1, ...}; cut / rich weights are recomputed with the
## reduced sd (mu unchanged). The exact criterion over the FULL grid is computed blockwise
## (ALC_BLOCK candidate columns at a time), so memory stays at a few hundred MB for ~15k cells.
##
## For long campaigns and simulations (73, 74) there is a second, "dense" engine (alc_dense_*, below):
## it keeps the whole posterior covariance of the grid in memory and updates it point by point, which
## makes a greedy step 100-1000 times cheaper than a pass of alc_scores(); same results.
## alc_grid_design() lays out the reference design of a conventional survey: a regular square grid.
##
## Coordinates in km (X_km, Y_km), as the GP is fitted. Needs MATERN_SHAPE (00_setup.R) for the
## default nu; matern_cor() of gp_helpers.R is used for non-half-integer nu only.

if (!exists("ALC_BLOCK")) ALC_BLOCK <- 1000L     # candidate columns per block (memory ~ grid x block x 16 B)

## ---- parallel blocks (fork; Linux / Euler) --------------------------------------------------------
## ALC_CORES worker processes share the big matrix products (parallel::mclapply forks the session, so the
## grid matrices are shared, not copied). This is what makes a full pass fast when R's BLAS is single-
## threaded (Euler's r/4.5.1: ~210 s per pass on 1 core, ~30 s with 8 workers). Set the BLAS / OpenMP
## threads to 1 before R starts when forking (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, as R/tools/alc.sh
## does), otherwise threads x workers oversubscribe the node. Default 1 (= serial); also read from the
## environment variable ALC_CORES. Windows: always serial (no fork).
if (!exists("ALC_CORES")) ALC_CORES <- as.integer(Sys.getenv("ALC_CORES", "1"))
.alc_cores  <- function() if (.Platform$OS.type == "windows" || !is.finite(ALC_CORES)) 1L else max(1L, as.integer(ALC_CORES))
.alc_chunks <- function(n, k) { k <- max(1L, min(as.integer(k), n)); unname(split(seq_len(n), cut(seq_len(n), k, labels = FALSE))) }
.alc_map <- function(chunks, f) {                    # lapply, forked over ALC_CORES workers; order kept
  nc <- .alc_cores()
  if (nc <= 1L || length(chunks) <= 1L) return(lapply(chunks, f))
  r <- parallel::mclapply(chunks, f, mc.cores = nc, mc.preschedule = TRUE)
  bad <- vapply(r, function(z) is.null(z) || inherits(z, "try-error"), logical(1))
  if (any(bad)) stop("alc: a parallel worker failed (", if (inherits(r[[which(bad)[1]]], "try-error"))
    conditionMessage(attr(r[[which(bad)[1]]], "condition")) else "no result -- out of memory? lower ALC_BLOCK or ALC_CORES", ")")
  r
}

## ---- covariance parameters of a fitted model -------------------------------------------------
## fit: the GPModel of a fit -- from fitGPModel(), or the GPModel object that was passed to gpboost()
## (an R6 object: gpboost() estimates its covariance parameters in place, so keep the handle; the
## booster itself has no accessor in gpboost >= 1.8) -- or a list with a $gpm element (alc_fit()).
## nu as fitted (fixed shape). Returns list(sigma2, rho, tau2, nu); GPBoost names: Error_term /
## Error_var (tau2), GP_var (sigma2), GP_range (rho).
alc_cov_pars <- function(fit, nu = MATERN_SHAPE) {
  gpm <- if (is.list(fit) && !is.null(fit$gpm)) fit$gpm else fit
  if (inherits(gpm, "gpb.Booster")) {
    if (is.function(gpm$get_gp_model)) gpm <- gpm$get_gp_model() else
      stop("alc_cov_pars: pass the GPModel object that was given to gpboost() (see alc_fit()), not the booster")
  }
  cp  <- gpm$get_cov_pars()
  if (is.matrix(cp)) cp <- cp[1, ]
  nm  <- names(cp)
  pick <- function(pat) { v <- as.numeric(cp[grepl(pat, nm, ignore.case = TRUE)][1])
    if (!is.finite(v)) stop("alc_cov_pars: no parameter matching '", pat, "' in ", paste(nm, collapse = ", ")); v }
  sh <- cp[grepl("shape|smooth", nm, ignore.case = TRUE)]
  if (length(sh) && is.finite(sh[1])) nu <- as.numeric(sh[1])
  list(sigma2 = pick("GP_var"), rho = pick("GP_range"), tau2 = pick("Error"), nu = nu)
}

## GPBoost fit with a Matern GP (fixed shape) whose covariance parameters stay readable: returns
## list(bst = the booster, gpm = its GPModel, pars = alc_cov_pars(gpm)). Needs make_gpb_gpm()
## (gp_helpers.R). finalize with alc_finalize(fit) when done (frees the C++ handles).
alc_fit <- function(X, y, coords, cfg, nu = MATERN_SHAPE) {
  gpm <- make_gpb_gpm(coords, "matern", nu)
  bst <- gpboost(data = X, label = y, gp_model = gpm, nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  list(bst = bst, gpm = gpm, pars = alc_cov_pars(gpm, nu))
}
alc_finalize <- function(fit) invisible(try(fit$bst$finalize(), silent = TRUE))

## ---- kernel ------------------------------------------------------------------------------------
## cross-distance matrix (|A| x |B|) in the units of the coordinates. From coordinate differences, not from
## |a|^2 + |b|^2 - 2 a.b: with UTM northings of ~4,500 km that shortcut loses 9 digits and returns up to 9 cm
## for the distance of a point to itself (2e-4 relative error of the covariance at re-sampled locations).
alc_dist <- function(A, B) {
  A <- as.matrix(A); B <- as.matrix(B)
  d2 <- outer(A[, 1L], B[, 1L], "-")^2
  for (j in seq_len(ncol(A))[-1L]) d2 <- d2 + outer(A[, j], B[, j], "-")^2
  sqrt(d2)
}
## Matern correlation of a distance matrix (Rasmussen-Williams parametrisation, as GPBoost / matern_cor)
alc_matern <- function(D, rho, nu) {
  if (nu == 0.5) return(exp(-D / rho))
  if (nu == 1.5) { x <- sqrt(3) * D / rho; return((1 + x) * exp(-x)) }
  if (nu == 2.5) { x <- sqrt(5) * D / rho; return((1 + x + x^2 / 3) * exp(-x)) }
  if (!exists("matern_cor")) stop("alc_matern: nu = ", nu, " needs matern_cor() (functions/gp_helpers.R)")
  R <- matern_cor(D, rho, nu); dim(R) <- dim(D); R
}
alc_k <- function(A, B, pars) pars$sigma2 * alc_matern(alc_dist(A, B), pars$rho, pars$nu)

## ---- posterior of the latent field given the locations S -----------------------------------------
## state: S (n x 2), pars, L = chol(K_SS + tau2 I) (upper triangular, Sigma = t(L) L)
alc_state <- function(S, pars) {
  S <- as.matrix(S); storage.mode(S) <- "double"
  Sigma <- alc_k(S, S, pars); diag(Sigma) <- diag(Sigma) + pars$tau2
  list(S = S, pars = pars, L = chol(Sigma), n = nrow(S))
}
## W_A = L^-T k(S, A)  (n x |A|), so that k(A, S) Sigma^-1 k(S, C) = t(W_A) W_C (column chunks in parallel)
.alc_W1 <- function(st, A) backsolve(st$L, alc_k(st$S, A, st$pars), transpose = TRUE)
alc_W <- function(st, A) {
  A <- as.matrix(A)
  if (.alc_cores() <= 1L || nrow(A) < 2000L) return(.alc_W1(st, A))
  do.call(cbind, .alc_map(.alc_chunks(nrow(A), .alc_cores()), function(i) .alc_W1(st, A[i, , drop = FALSE])))
}
## posterior latent variance at A (vector)
alc_var <- function(st, A, W = NULL) {
  if (is.null(W)) W <- alc_W(st, A)
  pmax(st$pars$sigma2 - colSums(W^2), 0)
}
## posterior latent covariance between A and C (|A| x |C|); small sets only (dense)
alc_cov <- function(st, A, C, W_A = NULL, W_C = NULL) {
  if (is.null(W_A)) W_A <- alc_W(st, A)
  if (is.null(W_C)) W_C <- alc_W(st, C)
  alc_k(A, C, st$pars) - crossprod(W_A, W_C)
}

## ---- the ALC criterion ------------------------------------------------------------------------------
## ALC_w(c) for every candidate row of C, integrated over the grid rows of G with weights w (length
## nrow(G)); W_G = alc_W(st, G) can be passed when it is reused. Candidates split over ALC_CORES workers,
## each works through its share in blocks of `block` columns.
alc_scores <- function(st, G, w, C, W_G = NULL, block = ALC_BLOCK) {
  G <- as.matrix(G); C <- as.matrix(C)
  if (length(w) != nrow(G)) stop("alc_scores: w must have one weight per grid row")
  if (is.null(W_G)) W_G <- alc_W(st, G)
  tau2 <- st$pars$tau2; sigma2 <- st$pars$sigma2
  one <- function(idx) {                                         # scores of the candidates C[idx, ]
    out <- numeric(length(idx))
    for (s0 in seq(1L, length(idx), by = block)) {
      j   <- s0:min(s0 + block - 1L, length(idx))
      Cb  <- C[idx[j], , drop = FALSE]
      W_C <- .alc_W1(st, Cb)
      Kn  <- alc_k(G, Cb, st$pars) - crossprod(W_G, W_C)       # k_n(g, c): grid x block
      den <- pmax(sigma2 - colSums(W_C^2), 0) + tau2            # k_n(c, c) + tau2
      out[j] <- colSums(w * Kn^2) / den
    }
    out
  }
  nc <- .alc_cores()
  if (nc <= 1L || nrow(C) < 50L) return(one(seq_len(nrow(C))))
  unlist(.alc_map(.alc_chunks(nrow(C), nc), one), use.names = FALSE)
}

## ---- weights ---------------------------------------------------------------------------------------
## mu, sd: latent mean / SD on the grid (log10); cut: the cutoff c (log10). Return a weight per cell.
alc_weight <- function(kind, sd, mu = NULL, cut = NULL) {
  switch(kind,
    map  = rep(1, length(sd)),
    cut  = stats::pnorm(-abs(mu - cut) / pmax(sd, 1e-12)),
    rich = stats::pnorm((mu - cut) / pmax(sd, 1e-12)),
    stop("alc_weight: unknown kind ", kind))
}
ALC_WEIGHTS <- c(map = "better map everywhere (w = 1)",
                 cut = "delineation: cells whose side of the cutoff is uncertain",
                 rich = "rich ground: cells probably above the cutoff")

## ---- greedy batch selection --------------------------------------------------------------------------
## Picks k rows of the candidate set C, one after another; each chosen point joins S as a pseudo-
## observation before the next pick (its value is not needed, see the header).
##   strategy  "alc": ALC with weight `kind` (map / cut / rich); needs G (grid coords), mu for cut / rich
##             "alm": the candidate with the largest posterior latent variance (Seo et al. 2000)
##             "maximin": farthest point from S u chosen (space filling; no model)
##             "random": a random sample of C (reference)
##   allow_repeat  may a candidate be picked twice (replicate at the same cell)? default FALSE
## Returns list(pick = row indices of C, hist = one row per step, scores0 = the criterion of every
## candidate before the first pick (alc / alm; NULL otherwise), w0 = the grid weights at step 0,
## sd0 = latent SD on the grid at step 0, state = the posterior state after the batch).
## hist columns: step, cand, score, ivar_map (mean latent variance over the grid), ivar_w0 (w0-weighted
## mean), both BEFORE the pick, plus dist_S = distance of the pick to the nearest existing point.
alc_greedy <- function(S, pars, C, k, strategy = "alc", kind = "map", G = NULL, mu = NULL, cut = NULL,
                       allow_repeat = FALSE, block = ALC_BLOCK, seed = NULL, verbose = TRUE,
                       track_grid = !is.null(G)) {
  S <- as.matrix(S); C <- as.matrix(C); if (!is.null(G)) G <- as.matrix(G)
  if (strategy == "alc" && is.null(G)) stop("alc_greedy: the alc strategy needs the grid G")
  if (strategy == "alc" && kind != "map" && (is.null(mu) || is.null(cut)))
    stop("alc_greedy: weight '", kind, "' needs mu (latent mean on the grid) and cut")
  if (!is.null(seed)) set.seed(seed)
  if (strategy == "alc") track_grid <- TRUE
  k <- min(k, if (allow_repeat) Inf else nrow(C))
  pick <- integer(0); hist <- data.frame(); scores0 <- NULL; w0 <- NULL; sd0 <- NULL
  Scur <- S
  if (strategy == "random") {
    pick <- sample.int(nrow(C), k, replace = allow_repeat)
  }
  for (j in seq_len(if (strategy == "random") 0L else k)) {
    t0 <- Sys.time()
    st <- alc_state(Scur, pars)
    sdG <- w <- ivar_map <- ivar_w0 <- NA_real_
    if (track_grid) {
      W_G <- alc_W(st, G)
      sdG <- sqrt(alc_var(st, G, W_G))
      w   <- if (strategy == "alc") alc_weight(kind, sdG, mu, cut) else rep(1, nrow(G))
      if (j == 1) { w0 <- w; sd0 <- sdG }
      ivar_map <- mean(sdG^2); ivar_w0 <- sum(w0 * sdG^2) / sum(w0)
    }
    sc <- switch(strategy,
      alc     = alc_scores(st, G, w, C, W_G = W_G, block = block),
      alm     = alc_var(st, C),
      maximin = { d <- alc_dist(C, Scur); apply(d, 1, min) },
      random  = NULL)
    if (strategy == "random") { i <- pick[j]; s_i <- NA_real_ } else {
      if (!allow_repeat && length(pick)) sc[pick] <- -Inf
      i <- which.max(sc); s_i <- sc[i]
      if (j == 1) scores0 <- sc
      pick <- c(pick, i)
    }
    hist <- rbind(hist, data.frame(step = j, cand = i, score = s_i, ivar_map = ivar_map, ivar_w0 = ivar_w0,
                                   dist_S = min(alc_dist(C[i, , drop = FALSE], Scur)),
                                   secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    if (verbose) cat(sprintf("  [%s%s] step %2d: cand %6d  score %.4g  ivar_map %.4f  (%.0f s)\n",
                             strategy, if (strategy == "alc") paste0("-", kind) else "", j, i, s_i,
                             ivar_map, hist$secs[j]))
    Scur <- rbind(Scur, C[i, , drop = FALSE])
  }
  if (strategy == "random") {                               # one posterior per step, for the curve
    for (j in seq_len(k)) {
      st <- alc_state(rbind(S, C[pick[seq_len(j - 1)], , drop = FALSE]), pars)
      ivar_map <- ivar_w0 <- NA_real_
      if (track_grid) { sdG <- sqrt(alc_var(st, G)); if (j == 1) { w0 <- rep(1, nrow(G)); sd0 <- sdG }
                        ivar_map <- mean(sdG^2); ivar_w0 <- ivar_map }
      hist <- rbind(hist, data.frame(step = j, cand = pick[j], score = NA_real_, ivar_map = ivar_map,
                                     ivar_w0 = ivar_w0, dist_S = min(alc_dist(C[pick[j], , drop = FALSE], st$S)),
                                     secs = NA_real_))
    }
    Scur <- rbind(S, C[pick, , drop = FALSE])
  }
  st <- alc_state(Scur, pars)
  if (track_grid) { sdG <- sqrt(alc_var(st, G))
    hist <- rbind(hist, data.frame(step = k + 1L, cand = NA_integer_, score = NA_real_, ivar_map = mean(sdG^2),
                                   ivar_w0 = sum(w0 * sdG^2) / sum(w0), dist_S = NA_real_, secs = NA_real_)) }
  list(pick = pick, hist = hist, scores0 = scores0, w0 = w0, sd0 = sd0, state = st)
}

## posterior mean of the latent field at A given the residuals r = y - F(x) observed at st$S
alc_mean <- function(st, A, r, W = NULL) {
  if (is.null(W)) W <- alc_W(st, A)
  as.numeric(crossprod(W, backsolve(st$L, r, transpose = TRUE)))
}

## ---- dense engine: candidates = integration cells = the rows of G -----------------------------------
## For long campaigns (73_alc_campaign.R) and the simulation study (74_alc_simulation.R): hundreds to
## thousands of greedy steps instead of 20. The engine holds the posterior covariance of the latent field
## on the grid given the sampled locations as
##   K_now = K - U U^T,        K = k_n(G, G)  (|G| x |G|, built once from the localities S),
## with one column u = k_now(., s) / sqrt(k_now(s, s) + tau2) per point s (a grid cell) added since.
## Adding a point costs O(|G| j) (j = pending columns) instead of a pass of alc_scores() (O(n |G|^2)).
## The numerators N_w(c) = sum_g w(g) K_now[g, c]^2 of the criterion are updated exactly with one
## matrix-vector product while the weights stay fixed (map), and recomputed -- after U is folded into K
## in place -- when the weights change (cut / rich). Memory: 8 |G|^2 bytes (the 14,573 cells of the
## 100 m grid: 1.7 GB; a 200 m grid: 0.1 GB).
## A measured residual z = y - F(x) at an added cell updates the posterior mean m of b on the grid by
##   m <- m + v (z - m[s]) / d,      v = k_now(., s) = u sqrt(d),   d = k_now(s, s) + tau2
## (sequential kriging, exact when applied in the order the points were added: alc_dense_update_mean()).
## The state is an environment (modified in place); alc_dense_clone() gives an independent copy (K is
## duplicated only when the copy first folds points into it), alc_dense_reset() takes all added points out
## again without a second copy of K.

## the state: posterior of b on the grid G given the locations S (optionally a precomputed st / W_G).
## build_K = FALSE skips the |G| x |G| matrix: columns are then computed when a point is added (enough for
## alm / maximin / random, which need no criterion numerators; O(n |G|) per added point).
alc_dense_new <- function(S, pars, G, block = ALC_BLOCK, st = NULL, W_G = NULL, build_K = TRUE) {
  S <- as.matrix(S); G <- as.matrix(G); storage.mode(G) <- "double"; nG <- nrow(G)
  if (is.null(st))  st  <- alc_state(S, pars)
  if (is.null(W_G)) W_G <- alc_W(st, G)
  e <- new.env(parent = emptyenv())
  K <- NULL
  if (build_K) {
    K <- matrix(0, nG, nG)
    blocks <- unname(split(seq_len(nG), ceiling(seq_len(nG) / block)))
    nc <- .alc_cores()
    for (r in seq(1L, length(blocks), by = nc)) {            # nc column blocks at a time (forked), filled in place
      bl  <- blocks[r:min(r + nc - 1L, length(blocks))]
      res <- .alc_map(bl, function(idx) alc_k(G, G[idx, , drop = FALSE], pars) - crossprod(W_G, W_G[, idx, drop = FALSE]))
      for (b in seq_along(bl)) K[, bl[[b]]] <- res[[b]]
      rm(res)
    }
  } else e$W_G <- W_G                                        # for the columns on demand
  e$G <- G; e$pars <- pars; e$tau2 <- pars$tau2
  e$dg     <- alc_var(st, G, W_G)                            # current posterior latent variance per cell
  e$dmin   <- apply(alc_dist(G, st$S), 1, min)               # distance to the nearest sampled location (maximin)
  e$picked <- logical(nG)                                    # cells added so far
  e$U <- matrix(0, nG, 64L); e$nu <- 0L                      # pending columns (zero padded), their number
  e$Uf <- list()                                             # columns already folded into K (for alc_dense_reset)
  e$dg0 <- e$dg; e$dmin0 <- e$dmin                           # the state before any point was added
  e$n_added <- 0L
  e$K <- K; rm(K)                                            # one reference only, so alc_dense_flush() works in place
  e
}
alc_dense_clone <- function(e) { e2 <- new.env(parent = emptyenv()); for (nm in ls(e)) assign(nm, get(nm, e), e2); e2 }

## current posterior covariance of every cell with cell i
alc_dense_col <- function(e, i) {
  v <- if (!is.null(e$K)) e$K[, i] else
    as.numeric(alc_k(e$G, e$G[i, , drop = FALSE], e$pars)) - as.numeric(crossprod(e$W_G, e$W_G[, i]))
  if (e$nu) v <- v - as.numeric(e$U %*% e$U[i, ])
  v
}
## add a sample at cell i. N, w: numerators and their (fixed) weights -> N is updated and returned.
## Returns list(i, v = k_now(., i) before the point, d = v[i] + tau2, u = v / sqrt(d), N).
alc_dense_add <- function(e, i, N = NULL, w = NULL) {
  v <- alc_dense_col(e, i)
  d <- max(v[i], 0) + e$tau2
  u <- v / sqrt(d)
  if (!is.null(N)) {                                         # N'(c) = N(c) - 2 u_c (K_now (w u))_c + u_c^2 sum(w u^2)
    if (is.null(e$K)) stop("alc_dense_add: the criterion numerators need the dense state (build_K = TRUE)")
    x <- w * u
    z <- as.numeric(e$K %*% x)
    if (e$nu) z <- z - as.numeric(e$U %*% crossprod(e$U, x))
    N <- N - 2 * u * z + u^2 * sum(x * u)
  }
  U <- e$U; e$U <- NULL                                      # move out, so the column is written in place
  if (e$nu == ncol(U)) { U2 <- matrix(0, nrow(U), 2L * ncol(U)); U2[, seq_len(ncol(U))] <- U; U <- U2 }
  U[, e$nu + 1L] <- u
  e$U <- U; e$nu <- e$nu + 1L
  e$dg <- pmax(e$dg - u^2, 0)
  e$dmin <- pmin(e$dmin, as.numeric(alc_dist(e$G, e$G[i, , drop = FALSE])))
  e$picked[i] <- TRUE; e$n_added <- e$n_added + 1L
  list(i = i, v = v, d = d, u = u, N = N)
}
## fold the pending columns into K (in place, blockwise): K <- K - U U^T
alc_dense_flush <- function(e, block = ALC_BLOCK) {
  if (is.null(e$K)) stop("alc_dense_flush / alc_dense_num: this state has no dense K (build_K = FALSE)")
  if (!e$nu) return(invisible(e))
  U <- e$U[, seq_len(e$nu), drop = FALSE]
  K <- e$K; e$K <- NULL                                      # move out: a single reference -> modified in place
  for (s0 in seq(1L, ncol(K), by = block)) {
    idx <- s0:min(s0 + block - 1L, ncol(K))
    K[, idx] <- K[, idx] - tcrossprod(U, U[idx, , drop = FALSE])
  }
  e$K <- K
  e$Uf[[length(e$Uf) + 1L]] <- U
  e$U <- matrix(0, nrow(U), 64L); e$nu <- 0L
  invisible(e)
}
## take all added points out again: the folded columns are added back to K in place (exact up to rounding),
## so one state serves several designs without a second |G| x |G| copy (alc_dense_clone() + folding has one)
alc_dense_reset <- function(e, block = ALC_BLOCK) {
  if (length(e$Uf)) {
    U <- do.call(cbind, e$Uf)
    K <- e$K; e$K <- NULL
    for (s0 in seq(1L, ncol(K), by = block)) {
      idx <- s0:min(s0 + block - 1L, ncol(K))
      K[, idx] <- K[, idx] + tcrossprod(U, U[idx, , drop = FALSE])
    }
    e$K <- K; e$Uf <- list()
  }
  e$U <- matrix(0, nrow(e$G), 64L); e$nu <- 0L
  e$dg <- e$dg0; e$dmin <- e$dmin0; e$picked <- logical(nrow(e$G)); e$n_added <- 0L
  invisible(e)
}
## numerators N_w(c) = sum_g w(g) K_now[g, c]^2 for every cell c (full pass; folds pending points first)
alc_dense_num <- function(e, w, block = ALC_BLOCK) {
  alc_dense_flush(e, block)
  nG <- nrow(e$G)
  if (length(w) != nG) stop("alc_dense_num: w must have one weight per grid cell")
  one <- function(idx) {
    out <- numeric(length(idx))
    for (s0 in seq(1L, length(idx), by = block)) {
      j <- s0:min(s0 + block - 1L, length(idx))
      out[j] <- colSums(w * e$K[, idx[j], drop = FALSE]^2)
    }
    out
  }
  nc <- .alc_cores()
  if (nc <= 1L || nG < 2000L) return(one(seq_len(nG)))
  unlist(.alc_map(.alc_chunks(nG, nc), one), use.names = FALSE)
}
## Greedy selection of k cells with the dense engine; the state e is advanced (the picks are added).
##   strategy  "alc" (kind map / cut / rich), "alm", "maximin", "random"  -- as alc_greedy()
##             "fixed": no selection, the next k cells of `cells` (a design known in advance, in sampling
##             order, e.g. alc_grid_design(); cells sampled already are skipped)
##   map (or weights w passed in): fixed weights, numerators N updated incrementally (pass the returned N
##     and w again to continue the same design); cut / rich: weights from the current sd and the latent
##     mean mu, recomputed before every pick (as 70_alc_design.R)
##   snapshots  numbers of added points (1..k) after which the variance per cell is kept ($dg_snap)
##   keep_u     keep the columns u (|G| x k; needed for alc_dense_update_mean())
##   stat       optional function(dg) -> named numeric vector, evaluated on the variance per cell before
##              every pick and at the end (extra columns of hist, e.g. other weighted variances)
## Returns list(pick, hist, U, d, N, w, w0, dg_snap). hist: step, cell, score, dist (km from the pick to
## the nearest sample at that moment), ivar_map and ivar_w0 = (w0-weighted) mean latent variance BEFORE the
## pick, with a last row (step k + 1) for the final state.
alc_dense_greedy <- function(e, k, strategy = "alc", kind = "map", mu = NULL, cut = NULL, N = NULL, w = NULL,
                             w0 = NULL, allow_repeat = FALSE, snapshots = integer(0), keep_u = TRUE, stat = NULL,
                             verbose = FALSE, block = ALC_BLOCK, cells = NULL) {
  nG <- nrow(e$G)
  if (strategy == "fixed") {                                 # a design known in advance: the next k of its cells
    if (is.null(cells)) stop("alc_dense_greedy: strategy 'fixed' needs the cells of the design (in sampling order)")
    if (!allow_repeat) { cells <- unique(cells); cells <- cells[!e$picked[cells]] }
    k <- min(k, length(cells))
  }
  k  <- min(k, if (allow_repeat) Inf else sum(!e$picked))
  fixed <- strategy == "alc" && (kind == "map" || !is.null(w))
  if (strategy == "alc" && !fixed && (is.null(mu) || is.null(cut)))
    stop("alc_dense_greedy: weight '", kind, "' needs mu (latent mean on the grid) and cut")
  if (fixed) { if (is.null(w)) w <- rep(1, nG); if (is.null(N)) N <- alc_dense_num(e, w, block) }
  pick <- integer(k); score <- ivar <- ivw <- dist <- rep(NA_real_, k + 1L); d <- numeric(k)
  U <- if (keep_u) matrix(0, nG, k) else NULL
  extra <- if (is.null(stat)) NULL else matrix(NA_real_, k + 1L, length(stat(e$dg)), dimnames = list(NULL, names(stat(e$dg))))
  dg_snap <- list(); t0 <- Sys.time()
  for (j in seq_len(k)) {
    if (strategy == "alc" && !fixed) { w <- alc_weight(kind, sqrt(e$dg), mu, cut); N <- alc_dense_num(e, w, block) }
    if (is.null(w0)) w0 <- if (strategy == "alc") w else rep(1, nG)
    sc <- switch(strategy, alc = N / (e$dg + e$tau2), alm = e$dg, maximin = e$dmin, random = stats::runif(nG),
                 fixed = rep(NA_real_, nG),
                 stop("alc_dense_greedy: unknown strategy ", strategy))
    if (!allow_repeat && strategy != "fixed") sc[e$picked] <- -Inf
    i <- if (strategy == "fixed") cells[j] else which.max(sc)
    ivar[j] <- mean(e$dg); ivw[j] <- sum(w0 * e$dg) / sum(w0); dist[j] <- e$dmin[i]
    if (!is.null(stat)) extra[j, ] <- stat(e$dg)
    a <- alc_dense_add(e, i, N = if (fixed) N else NULL, w = w)
    if (fixed) N <- a$N
    pick[j] <- i; score[j] <- sc[i]; d[j] <- a$d
    if (keep_u) U[, j] <- a$u
    if (j %in% snapshots) dg_snap[[as.character(j)]] <- e$dg
    if (verbose && (j %% 100L == 0L || j == k))
      cat(sprintf("  [%s%s] %4d points: mean latent variance %.5f (%.1f %% of the start)  (%.0f s)\n", strategy,
                  if (strategy == "alc") paste0("-", kind) else "", j, mean(e$dg), 100 * mean(e$dg) / ivar[1],
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  if (is.null(w0)) w0 <- rep(1, nG)
  ivar[k + 1L] <- mean(e$dg); ivw[k + 1L] <- sum(w0 * e$dg) / sum(w0)
  hist <- data.frame(step = seq_len(k + 1L), cell = c(pick, NA_integer_), score = score, dist = dist,
                     ivar_map = ivar, ivar_w0 = ivw)
  if (!is.null(stat)) { extra[k + 1L, ] <- stat(e$dg); hist <- cbind(hist, extra) }
  list(pick = pick, hist = hist, U = U, d = d, N = N, w = w, w0 = w0, dg_snap = dg_snap)
}
## posterior mean of b on the grid after the residuals z = y - F(x) were measured at the cells `pick`
## (in the order they were added; U, d from alc_dense_greedy() / alc_dense_add())
alc_dense_update_mean <- function(m, pick, U, d, z) {
  for (j in seq_along(pick)) m <- m + U[, j] * ((z[j] - m[pick[j]]) / sqrt(d[j]))
  m
}

## latent variance per cell after the cells `cells` were sampled as well, in one step (e is not changed):
##   dg' = dg - diag(V (V[cells, ] + tau2 I)^-1 V^T),      V = k_now(., cells)
## the same result as adding the cells one by one (alc_dense_add), without the path in between. Works with
## and without the dense K (build_K = FALSE: V from the kernel and W_G, O(n |G| |cells|)). V is formed
## `block` grid rows at a time, so the memory stays at block x |cells| numbers whatever the size of the grid
## (the designs of a campaign are evaluated in forked workers side by side).
alc_dense_after <- function(e, cells, block = 2L * ALC_BLOCK) {
  cells <- as.integer(cells)
  if (!length(cells)) return(e$dg)
  nG <- nrow(e$G); Gc <- e$G[cells, , drop = FALSE]
  Wc <- if (is.null(e$K)) e$W_G[, cells, drop = FALSE] else NULL
  Uc <- if (e$nu) e$U[cells, seq_len(e$nu), drop = FALSE] else NULL
  rows <- function(i) {                                      # k_now(G[i, ], cells): |i| x |cells|
    V <- if (!is.null(e$K)) e$K[i, cells, drop = FALSE] else
      alc_k(e$G[i, , drop = FALSE], Gc, e$pars) - crossprod(e$W_G[, i, drop = FALSE], Wc)
    if (e$nu) V <- V - tcrossprod(e$U[i, seq_len(e$nu), drop = FALSE], Uc)
    V
  }
  M <- rows(cells); diag(M) <- diag(M) + e$tau2
  R <- chol(M)
  red <- numeric(nG)
  for (s0 in seq(1L, nG, by = block)) {
    i <- s0:min(s0 + block - 1L, nG)
    red[i] <- colSums(backsolve(R, t(rows(i)), transpose = TRUE)^2)
  }
  pmax(e$dg - red, 0)
}

## ---- the regular survey grid (reference design) ------------------------------------------------------
## The usual layout of a soil-geochemical survey: stations on a regular square lattice over the whole area,
## laid out without a model and without regard to the samples that exist already.
## alc_grid_design(G, n): n cells of the grid G (coordinates in km) on such a lattice, aligned with the
## coordinate axes. Every lattice node is moved to the cell it falls in; nodes outside the cells of G are
## dropped. The spacing is the largest one that puts at least n nodes on G for the given origin; the few
## surplus nodes (a lattice cannot hit every n exactly) are left off the end of the last, northernmost
## line, so the design has exactly n points and can be compared with the other strategies at the same n.
##   spacing  instead of n: the lattice with this spacing (km), all its nodes (no thinning)
##   origin   shift of the lattice in units of the spacing, c(u, v) in [0, 1)^2; default: random
##   dmin     optional, the "infill" variant of the same survey: distance (km) of every cell of G to the nearest
##            existing sample. Nodes with an existing sample within clear x spacing (default: half the spacing,
##            i.e. the node's own lattice cell is occupied) are left out, so the lattice only fills the gaps;
##            the spacing is again the largest one that leaves n stations.
## The random origin comes from the random number stream of the caller: set.seed() before for a reproducible design.
## Returns list(cells = rows of G in lattice order (west -> east within south -> north), spacing (km),
## n_lattice = nodes on G before the surplus was left off, origin).
alc_grid_design <- function(G, n = NULL, spacing = NULL, origin = NULL, dmin = NULL, clear = 0.5) {
  G <- as.matrix(G)
  if (is.null(n) == is.null(spacing)) stop("alc_grid_design: give either n or spacing")
  if (!is.null(dmin) && length(dmin) != nrow(G)) stop("alc_grid_design: dmin must have one distance per cell of G")
  ux  <- sort(unique(round(G[, 1L], 6))); uy <- sort(unique(round(G[, 2L], 6)))
  res <- min(diff(ux), diff(uy))                             # cell size of G
  x0  <- ux[1L]; y0 <- uy[1L]
  ix  <- as.integer(round((G[, 1L] - x0) / res)); iy <- as.integer(round((G[, 2L] - y0) / res))
  nx  <- max(ix) + 1L; ny <- max(iy) + 1L
  id  <- matrix(0L, nx, ny); id[cbind(ix + 1L, iy + 1L)] <- seq_len(nrow(G))   # cell (ix, iy) -> row of G, 0 = no cell
  if (is.null(origin)) origin <- stats::runif(2)
  nodes <- function(h) {                                     # rows of G hit by the lattice with spacing h
    jx <- floor((origin[1L] + seq(0, ceiling(nx * res / h))) * h / res)   # cell index of x0 - res/2 + (u + k) h
    jy <- floor((origin[2L] + seq(0, ceiling(ny * res / h))) * h / res)
    jx <- unique(jx[jx < nx]); jy <- unique(jy[jy < ny])
    hit <- as.vector(id[jx + 1L, jy + 1L]); hit <- hit[hit > 0L]   # jx fastest: west -> east within south -> north
    if (!is.null(dmin)) hit <- hit[dmin[hit] >= clear * h]   # infill: no station where a sample exists already
    hit
  }
  if (!is.null(spacing)) { if (spacing < res) stop("alc_grid_design: spacing below the cell size of G")
    cells <- nodes(spacing); return(list(cells = cells, spacing = spacing, n_lattice = length(cells), origin = origin)) }
  n <- as.integer(n)
  if (n < 1L || n > nrow(G)) stop("alc_grid_design: n must be between 1 and the number of cells")
  h0 <- sqrt(nrow(G) * res^2 / n)                            # spacing of n nodes on the area of G
  hs <- h0 * exp(seq(log(1.5), log(0.25), length.out = 900L)) # from too coarse to too fine, 0.2 % steps
  hs <- hs[hs >= res]
  cells <- NULL
  for (h in hs) { cells <- nodes(h); if (length(cells) >= n) break }
  if (length(cells) < n) { h <- res; cells <- nodes(h) }
  if (length(cells) < n) stop("alc_grid_design: no lattice with ", n, " nodes on this grid")
  nl <- length(cells)
  if (nl > n) cells <- cells[seq_len(n)]                     # the last line is shorter by the surplus nodes
  list(cells = cells, spacing = h, n_lattice = nl, origin = origin)
}

## ---- misc ---------------------------------------------------------------------------------------------
## mean pinball loss of the quantile q at level tau
alc_pinball <- function(y, q, tau) mean((y - q) * (tau - (y < q)))
