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
## cross-distance matrix (|A| x |B|) in the units of the coordinates
alc_dist <- function(A, B) {
  A <- as.matrix(A); B <- as.matrix(B)
  d2 <- outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B)
  sqrt(pmax(d2, 0))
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

## ---- misc ---------------------------------------------------------------------------------------------
## mean pinball loss of the quantile q at level tau
alc_pinball <- function(y, q, tau) mean((y - q) * (tau - (y < q)))
