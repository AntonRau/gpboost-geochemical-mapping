## 74_alc_simulation.R -- do the designs deliver on a known truth? Simulation study for stage 7.
##
## The retrospective benchmark (71) can only pick among existing localities and is scored on other existing
## localities. Here the truth is simulated, so a strategy may sample ANY grid cell and is scored against the
## whole, known latent field. A sample at cell s returns y = L(s) + eps, eps ~ N(0, tau2). Every strategy adds
## SIM_BUDGET samples in batches of SIM_BATCH: pick a batch, receive its assays, update, pick the next.
## Two worlds (SIM_MODES):
##   "conditional"  L = mu + e, e ~ N(0, K_n): a draw from the posterior of the latent field given the real
##                  assays (mu, K_n = latent mean and covariance of the design model of 70). Every realisation
##                  is a ground truth the fitted model considers possible for the quadrangle. The covariance
##                  parameters are the fitted ones and known to the strategies. Question: how much does each
##                  strategy gain on the real sample geometry if the model is right?
##   "refit"        L = m + b on the grid and at the real locality coordinates, b a Matern GP with the fitted
##                  parameters (or SIM_TRUE_NU / SIM_TRUE_RHO_FACTOR), the localities observed with noise.
##                  Before every batch a GP (constant mean, Matern nu = MATERN_SHAPE) is refitted by maximum
##                  likelihood to all assays so far (fit_gp(), GPBoost); design and map use the ESTIMATES.
##                  Question: does the ranking survive parameter uncertainty (and a wrong smoothness)?
## Strategies (SIM_STRATEGIES): alc_map, alc_cut, alc_rich, alm, maximin, random -- as in 71. cut / rich use the
## current latent mean, so they adapt to the assays; in the conditional world the others do not depend on the
## assays and their designs are computed once.
##   grid, grid_infill   the conventional survey (alc_grid_design(), functions/alc.R): SIM_BUDGET stations on a regular
##                  square lattice over the whole map, with a random origin per realisation; grid_infill leaves out
##                  the stations that have an existing sample within half the spacing. The lattice is fixed before
##                  the first assay and its stations are sampled in random order over the batches, so only the
##                  LAST point of its curve (n = SIM_BUDGET) is the complete grid.
## Common random numbers: within a realisation every strategy sees the same field and the same noise at a
## cell, so strategy - random is a paired comparison (75_alc_simulation_figures.R).
## Scores after every batch, against the truth on the whole simulation grid (log10 scale):
##   rmse_map             RMSE of the latent mean over all cells
##   rmse_far, rmse_near  the same over the cells farther / nearer than SIM_FAR_KM from today's samples
##   rmse_rich            over the truly rich cells (L > c)
##   misclass, sens       share of cells on the wrong side of the cutoff c; share of truly rich cells predicted rich
##   top5                 overlap of the predicted and the true top 5 % of the cells (cutoff-free "where is the ore")
##   ivar_map             mean posterior latent variance = what the model expects rmse_map^2 to be (calibration)
##   hits, mean_L_new     new samples whose true latent value exceeds c; mean true latent value at the new samples
##   sigma2, rho_km, tau2 covariance parameters in use (refit: the estimates)
## Grid: SIM_GRID_M (default 200 m, every second cell of the 100 m grid in both directions): candidates and scoring
## cells. 100 m is possible (16 times the cost; about 4 GB per worker).
## Inputs: alc_design_pars.csv and alc_design_grid.csv of 70_alc_design.R. The conditional world needs no model fit.
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/74_alc_simulation.R")      (ends with the figures of 75)
##       on Euler:  bash R/tools/alc.sh sim
## Settings (set before source()):
##   SIM_MODES        c("conditional", "refit")
##   SIM_REPS         100    realisations, conditional world     SIM_REPS_REFIT  30   realisations, refit world
##   SIM_BUDGET       200    new samples per strategy            SIM_BATCH       20   samples per batch
##   SIM_GRID_M       200    SIM_FAR_KM  1    SIM_STRATEGIES  (all eight)
##   SIM_ADD          NULL   strategies to ADD to an earlier run, e.g. SIM_ADD <- c("grid", "grid_infill"): only these are
##                           simulated and their rows are merged into the existing alc_sim_<world>.csv. The truths and the
##                           assay noise of a realisation do not depend on the strategies (they are drawn first, from the
##                           seed of the realisation), so the new rows are paired with the old ones; this is checked.
##                           Use the settings of the earlier run (SIM_MODES, SIM_REPS, SIM_BUDGET, SIM_TRUE_NU, cutoff).
##   SIM_TRUE_NU      NULL   refit world: smoothness of the TRUE field (e.g. 1.5; its range parameter is set so that
##                           the effective range stays the fitted one); SIM_TRUE_RHO_FACTOR 1 multiplies that range
##   ALC_CUTOFF_PPM   NULL   another cutoff than the one of 70
##   ALC_CORES               realisations run in parallel (forked workers; alc.sh sets it to the job's cores)
## Outputs (results/7_design): alc_sim_<world>.csv (one row per realisation x strategy x batch); 75 adds the
## summaries and figures.

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/alc.R")

if (!exists("SIM_MODES"))       SIM_MODES       <- c("conditional", "refit")
if (!exists("SIM_REPS"))        SIM_REPS        <- 100L
if (!exists("SIM_REPS_REFIT"))  SIM_REPS_REFIT  <- 30L
if (!exists("SIM_BUDGET"))      SIM_BUDGET      <- 200L
if (!exists("SIM_BATCH"))       SIM_BATCH       <- 20L
if (!exists("SIM_GRID_M"))      SIM_GRID_M      <- 200
if (!exists("SIM_FAR_KM"))      SIM_FAR_KM      <- 1
if (!exists("SIM_STRATEGIES"))  SIM_STRATEGIES  <- c("alc_map", "alc_cut", "alc_rich", "alm", "maximin", "random", "grid", "grid_infill")
if (!exists("SIM_ADD"))         SIM_ADD         <- NULL
if (!is.null(SIM_ADD))          SIM_STRATEGIES  <- SIM_ADD
if (!exists("SIM_TRUE_NU"))     SIM_TRUE_NU     <- NULL
if (!exists("SIM_TRUE_RHO_FACTOR")) SIM_TRUE_RHO_FACTOR <- 1
if (!exists("ALC_CUTOFF_PPM"))  ALC_CUTOFF_PPM  <- NULL
t_all <- Sys.time()

## ---- inputs from 70 ------------------------------------------------------------------------------------
for (f in c("alc_design_pars.csv", "alc_design_grid.csv")) if (!file.exists(out_file(f)))
  stop(basename(out_file(f)), " not found in ", dirname(out_file(f)), " -- run R/7_design/70_alc_design.R first")
dp   <- read.csv(out_file("alc_design_pars.csv"), stringsAsFactors = FALSE)
pars <- list(sigma2 = dp$sigma2, rho = dp$rho_km, tau2 = dp$tau2, nu = dp$nu)
cut_ppm <- if (!is.null(ALC_CUTOFF_PPM)) as.numeric(ALC_CUTOFF_PPM) else dp$cutoff_ppm
cut  <- log10(cut_ppm)
gd   <- read.csv(out_file("alc_design_grid.csv"))
gstep <- SIM_GRID_M / GRID_M
if (gstep != round(gstep) || gstep < 1) stop("SIM_GRID_M must be a multiple of GRID_M = ", GRID_M)
if (gstep > 1) gd <- gd[round((gd$X - min(gd$X)) / GRID_M) %% gstep == 0 & round((gd$Y - min(gd$Y)) / GRID_M) %% gstep == 0, ]
G <- cbind(gd$X, gd$Y) / COORD_SCALE; S <- cbind(model$X_km, model$Y_km); nG <- nrow(G); nS <- nrow(S)
SIM_BUDGET <- min(SIM_BUDGET, nG - 1L)
n_batches  <- ceiling(SIM_BUDGET / SIM_BATCH)
batch_size <- function(t) min(SIM_BATCH, SIM_BUDGET - (t - 1L) * SIM_BATCH)            # size of batch t
N_CORES <- .alc_cores()
cat(sprintf("Simulation study for %s: %d localities, %d cells (%d m grid), budget %d in batches of %d, cutoff %.4g ppm, %d worker(s)\n",
            TARGET, nS, nG, SIM_GRID_M, SIM_BUDGET, SIM_BATCH, cut_ppm, N_CORES))
cat(sprintf("fitted model (Matern %s): sigma2 = %.4f, rho = %.3f km, tau2 = %.4f\n", NU_LAB, pars$sigma2, pars$rho, pars$tau2))

## ---- shared pieces -----------------------------------------------------------------------------------------
kind_of <- function(stg) sub("^alc_", "", stg)
## scores of a map (mean m, variance dg per cell) against the truth L; new = cells sampled so far
score <- function(m, dg, L, far, new) {
  err2 <- (m - L)^2; rich <- L > cut; k5 <- ceiling(0.05 * length(L))
  c(rmse_map = sqrt(mean(err2)), rmse_far = sqrt(mean(err2[far])), rmse_near = sqrt(mean(err2[!far])),
    rmse_rich = if (any(rich)) sqrt(mean(err2[rich])) else NA_real_,
    misclass = mean((m > cut) != rich), sens = if (any(rich)) mean(m[rich] > cut) else NA_real_,
    top5 = length(intersect(order(m, decreasing = TRUE)[seq_len(k5)], order(L, decreasing = TRUE)[seq_len(k5)])) / k5,
    ivar_map = mean(dg), n_rich = sum(rich),
    hits = if (length(new)) sum(L[new] > cut) else 0, mean_L_new = if (length(new)) mean(L[new]) else NA_real_)
}
row_of <- function(world, rep, stg, n, sc, p) data.frame(world = world, rep = rep, strategy = stg, n = n, t(sc),
                                                        sigma2 = p$sigma2, rho_km = p$rho, tau2 = p$tau2)
## a batch from the state e with strategy stg (current latent mean m for cut / rich; cells = the stations of a
## design that is fixed in advance, of which the next k are taken)
pick_batch <- function(e, stg, k, m, N = NULL, w = NULL, cells = NULL)
  if (startsWith(stg, "alc_")) alc_dense_greedy(e, k, "alc", kind_of(stg), mu = m, cut = cut, N = N, w = w) else
    if (!is.null(cells)) alc_dense_greedy(e, k, "fixed", cells = cells) else alc_dense_greedy(e, k, stg)
## the regular grids: one lattice of SIM_BUDGET stations per realisation, in the (random) order they are sampled.
## Laid out before the realisations run, from seeds of their own, so the random numbers of a realisation (truth,
## noise, random design) are the same with and without these strategies.
GRID_STRATEGIES <- intersect(SIM_STRATEGIES, c("grid", "grid_infill"))
dmin_S   <- apply(alc_dist(G, S), 1, min)                     # distance of every cell to the nearest existing sample
GRID_DES <- lapply(setNames(nm = GRID_STRATEGIES), function(stg) lapply(seq_len(max(SIM_REPS, SIM_REPS_REFIT)), function(r) {
  set.seed(SEED + 30000L + r); d <- alc_grid_design(G, SIM_BUDGET, dmin = if (stg == "grid_infill") dmin_S)
  d$cells[sample.int(length(d$cells))] }))
grid_of <- function(stg, r) if (stg %in% GRID_STRATEGIES) GRID_DES[[stg]][[r]] else NULL
## write the rows of a world; SIM_ADD: merged into the file of the earlier run after checking that the truths agree
## (before the first new sample nothing depends on the strategy: same number of rich cells, same error of the map)
write_sim <- function(res, file) {
  if (!is.null(SIM_ADD) && file.exists(file)) {
    old <- read.csv(file, stringsAsFactors = FALSE); old <- old[!old$strategy %in% SIM_ADD, ]
    a <- old[old$n == 0, ]; a <- a[!duplicated(a$rep), c("rep", "n_rich", "rmse_map")]
    b <- res[res$n == 0, ]; b <- b[!duplicated(b$rep), c("rep", "n_rich", "rmse_map")]
    k <- merge(a, b, by = "rep")
    if (nrow(k) != nrow(a) || nrow(k) != nrow(b) || !setequal(old$n, res$n) || any(k$n_rich.x != k$n_rich.y) ||
        max(abs(k$rmse_map.x / k$rmse_map.y - 1)) > 1e-3)
      stop("SIM_ADD: ", basename(file), " was computed with other settings (realisations, budget, batch, grid, cutoff or truth) -- nothing written")
    cat(sprintf("   SIM_ADD: %s merged into %s (%d realisations, same truths as the %d strategies there)\n",
                paste(SIM_ADD, collapse = ", "), basename(file), nrow(k), length(unique(old$strategy))))
    res <- rbind(old[, names(res)], res)
  } else if (!is.null(SIM_ADD)) cat(sprintf("   SIM_ADD: %s not found, written with the added strategies only\n", basename(file)))
  write.csv(res, file, row.names = FALSE)
  res
}
run_reps <- function(reps, fun) {                             # realisations in parallel (forked), results row-bound
  one <- function(r) { ALC_CORES <<- 1L; fun(r) }             # no nested forking inside a worker
  res <- if (N_CORES > 1L && .Platform$OS.type != "windows")
    parallel::mclapply(reps, one, mc.cores = N_CORES, mc.preschedule = FALSE) else lapply(reps, one)
  ALC_CORES <<- N_CORES
  bad <- vapply(res, function(z) !is.data.frame(z), logical(1))
  if (any(bad)) { msg <- res[[which(bad)[1]]]
    stop("simulation: ", sum(bad), " realisation(s) failed, first: ", if (inherits(msg, "try-error")) conditionMessage(attr(msg, "condition")) else "no result (memory?)") }
  do.call(rbind, res)
}

## ==== world 1: conditional on the real assays, known parameters ===============================================
if ("conditional" %in% SIM_MODES) {
  cat(sprintf("\n== conditional world: %d realisations of the latent field given the real assays ==\n", SIM_REPS))
  t0  <- Sys.time()
  e0  <- alc_dense_new(S, pars, G)
  far <- e0$dmin > SIM_FAR_KM
  mu0 <- gd$mu_log10
  Rc  <- chol(e0$K + diag(1e-8 * pars$sigma2, nG))            # e = t(Rc) z ~ N(0, K_n)
  cat(sprintf("   %.0f %% of the cells are farther than %g km from a sample; P(L > c) averages %.1f %% over the grid\n",
              100 * mean(far), SIM_FAR_KM, 100 * mean(pnorm((mu0 - cut) / sqrt(e0$dg)))))
  ## the designs that do not depend on the assays: once for all realisations
  fixed <- list()
  for (stg in intersect(SIM_STRATEGIES, c("alc_map", "alm", "maximin"))) {
    e <- alc_dense_clone(e0); r <- pick_batch(e, stg, SIM_BUDGET, mu0)
    fixed[[stg]] <- list(pick = r$pick, U = r$U, d = r$d, ivar = r$hist$ivar_map)   # ivar[n + 1] = after n points
  }
  cat(sprintf("   fixed designs (%s) ready after %.0f s\n", paste(names(fixed), collapse = ", "), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  one_cond <- function(r) {
    set.seed(SEED + 10000L + r)
    L   <- mu0 + as.numeric(crossprod(Rc, rnorm(nG)))            # the truth of this realisation
    eps <- rnorm(nG, 0, sqrt(pars$tau2))                         # assay noise of every cell (shared by the strategies)
    y   <- L + eps
    out <- list()
    for (stg in SIM_STRATEGIES) {
      m <- mu0; new <- integer(0)
      if (stg %in% names(fixed)) {                               # known design: only the mean follows the assays
        f <- fixed[[stg]]; dg0 <- e0$dg
        out[[length(out) + 1L]] <- row_of("conditional", r, stg, 0L, score(m, dg0, L, far, new), pars)
        for (t in seq_len(n_batches)) { j <- ((t - 1L) * SIM_BATCH + 1L):min(t * SIM_BATCH, SIM_BUDGET)
          m <- alc_dense_update_mean(m, f$pick[j], f$U[, j, drop = FALSE], f$d[j], y[f$pick[j]]); new <- c(new, f$pick[j])
          dg <- dg0 - rowSums(f$U[, seq_len(max(j)), drop = FALSE]^2)
          out[[length(out) + 1L]] <- row_of("conditional", r, stg, max(j), score(m, pmax(dg, 0), L, far, new), pars) }
      } else {                                                   # random, cut, rich, the grids: their own state
        e <- alc_dense_clone(e0)
        out[[length(out) + 1L]] <- row_of("conditional", r, stg, 0L, score(m, e$dg, L, far, new), pars)
        for (t in seq_len(n_batches)) {
          b <- pick_batch(e, stg, batch_size(t), m, cells = grid_of(stg, r))
          m <- alc_dense_update_mean(m, b$pick, b$U, b$d, y[b$pick]); new <- c(new, b$pick)
          out[[length(out) + 1L]] <- row_of("conditional", r, stg, length(new), score(m, e$dg, L, far, new), pars) }
        rm(e)
      }
    }
    do.call(rbind, out)
  }
  res <- run_reps(seq_len(SIM_REPS), one_cond)
  res <- write_sim(res, out_file("alc_sim_conditional.csv"))
  cal <- aggregate(cbind(mse = rmse_map^2, ivar_map) ~ n, res[res$strategy == SIM_STRATEGIES[1], ], mean)
  cat(sprintf("   done in %.1f min | calibration (%s): realised MSE / expected (posterior variance) = %.3f at n = 0, %.3f at n = %d\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")), SIM_STRATEGIES[1], cal$mse[1] / cal$ivar_map[1],
              cal$mse[nrow(cal)] / cal$ivar_map[nrow(cal)], cal$n[nrow(cal)]))
  rm(e0, Rc, fixed); invisible(gc())
}

## ==== world 2: synthetic field, parameters re-estimated before every batch =====================================
if ("refit" %in% SIM_MODES) {
  true <- pars; tag <- "refit"
  if (!is.null(SIM_TRUE_NU) || SIM_TRUE_RHO_FACTOR != 1) {       # a truth the fitted model family does not contain
    true$nu  <- if (is.null(SIM_TRUE_NU)) pars$nu else SIM_TRUE_NU
    eff      <- matern_eff_range(pars$rho, pars$nu) * SIM_TRUE_RHO_FACTOR
    true$rho <- uniroot(function(r) matern_eff_range(r, true$nu) - eff, c(1e-3, 100) * pars$rho)$root
    tag <- sprintf("refit_nu%s%s", gsub("\\.", "", format(true$nu)), if (SIM_TRUE_RHO_FACTOR != 1) sprintf("_range%s", format(SIM_TRUE_RHO_FACTOR)) else "")
  }
  cat(sprintf("\n== %s world: %d synthetic fields (true nu = %g, rho = %.3f km, effective range %.2f km), GP refitted before every batch ==\n",
              tag, SIM_REPS_REFIT, true$nu, true$rho, matern_eff_range(true$rho, true$nu)))
  t0  <- Sys.time()
  m0  <- mean(model$y_log10)                                     # level of the synthetic field
  A   <- rbind(S, G)
  Rj  <- chol(alc_k(A, A, true) + diag(1e-8 * true$sigma2, nS + nG))   # b = t(Rj) z at the localities and the cells
  far <- apply(alc_dist(G, S), 1, min) > SIM_FAR_KM
  ones <- function(n) matrix(1, n, 1)
  one_refit <- function(r) {
    set.seed(SEED + 20000L + r)
    b   <- as.numeric(crossprod(Rj, rnorm(nS + nG)))
    L   <- m0 + b[nS + seq_len(nG)]                               # the truth on the grid
    eps <- rnorm(nG, 0, sqrt(true$tau2)); yG <- L + eps          # an assay of every cell, shared by the strategies
    yS  <- m0 + b[seq_len(nS)] + rnorm(nS, 0, sqrt(true$tau2))   # the "existing" assays
    out <- list()
    for (stg in SIM_STRATEGIES) {
      D <- S; yD <- yS; new <- integer(0); p_hat <- pars; beta <- m0
      for (t in 0:n_batches) {
        fit <- tryCatch(fit_gp(D, yD, ones(nrow(D))), error = function(e) NULL)
        if (!is.null(fit)) { ph <- tryCatch(alc_cov_pars(fit, MATERN_SHAPE), error = function(e) NULL)
          if (!is.null(ph) && all(is.finite(unlist(ph))) && ph$sigma2 > 0 && ph$rho > 0) {
            p_hat <- ph; p_hat$tau2 <- max(p_hat$tau2, 1e-8); beta <- as.numeric(fit$get_coef())[1] } }
        st  <- alc_state(D, p_hat); W_G <- alc_W(st, G)
        m   <- beta + alc_mean(st, G, yD - beta, W_G)
        e   <- alc_dense_new(D, p_hat, G, st = st, W_G = W_G, build_K = startsWith(stg, "alc_"))
        out[[length(out) + 1L]] <- row_of(tag, r, stg, length(new), score(m, e$dg, L, far, new), p_hat)
        if (t == n_batches) break
        e$picked[new] <- TRUE                                     # a cell is sampled once
        pk  <- pick_batch(e, stg, batch_size(t + 1L), m, cells = grid_of(stg, r))$pick
        D   <- rbind(D, G[pk, , drop = FALSE]); yD <- c(yD, yG[pk]); new <- c(new, pk)
        rm(e)
      }
    }
    do.call(rbind, out)
  }
  res <- run_reps(seq_len(SIM_REPS_REFIT), one_refit)
  res <- write_sim(res, out_file(sprintf("alc_sim_%s.csv", tag)))
  est_of <- if ("random" %in% res$strategy) "random" else SIM_STRATEGIES[1]
  est <- aggregate(cbind(sigma2, rho_km, tau2) ~ n, res[res$strategy == est_of, ], median)
  cat(sprintf("   done in %.1f min | median estimates (%s design) at n = 0: sigma2 %.3f, rho %.3f km, tau2 %.3f | at n = %d: %.3f, %.3f, %.3f\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")), est_of, est$sigma2[1], est$rho_km[1], est$tau2[1], est$n[nrow(est)],
              est$sigma2[nrow(est)], est$rho_km[nrow(est)], est$tau2[nrow(est)]))
  rm(Rj); invisible(gc())
}
cat(sprintf("\n74_alc_simulation done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
source("R/7_design/75_alc_simulation_figures.R")
