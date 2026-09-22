## 07_bayes_linreg.R -- the textbook model: Bayesian linear regression (weight space).
##   f(x) = phi(x)^T w,  w ~ N(0, sigma_p2 I),  y = f(x) + eps,  eps ~ N(0, sigma_n2).
## (A) degree-2 coordinate trend (finite rank; hyperparameters via evidence).
## (B) random Fourier features -> implied kernel approximates the Matern GP.
## Same random folds as IDW/GP -> directly comparable.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

## ---- closed form (Rasmussen & Williams, eqs. 2.11-2.12) -------------------
## A = Phi^T Phi / sn2 + I / sp2   (M x M),  mN = A^{-1} Phi^T y / sn2
blr_predict <- function(Phi_tr, y, Phi_te, sp2, sn2) {
  M  <- ncol(Phi_tr)
  A  <- crossprod(Phi_tr) / sn2 + diag(M) / sp2
  R  <- chol(A)                                   # A = t(R) %*% R
  mN <- backsolve(R, forwardsolve(t(R), crossprod(Phi_tr, y))) / sn2
  U  <- forwardsolve(t(R), t(Phi_te))             # R^{-T} phi*^T
  list(mean = as.numeric(Phi_te %*% mN),
       var  = colSums(U^2) + sn2)                 # phi* A^{-1} phi* + sn2
}

## negative log-evidence (Bishop 3.5.1) for ML estimation of (sp2, sn2)
blr_negevidence <- function(par, Phi, y) {
  sp2 <- exp(par[1]); sn2 <- exp(par[2]); M <- ncol(Phi); n <- nrow(Phi)
  A <- crossprod(Phi) / sn2 + diag(M) / sp2
  R <- chol(A)
  mN <- backsolve(R, forwardsolve(t(R), crossprod(Phi, y))) / sn2
  E  <- 0.5 / sn2 * sum((y - Phi %*% mN)^2) + 0.5 / sp2 * sum(mN^2)
  ev <- -0.5 * M * log(sp2) - 0.5 * n * log(sn2) - E -
         sum(log(diag(R))) - 0.5 * n * log(2 * pi)
  -ev
}
blr_fit <- function(Phi, y) {
  o <- optim(c(log(var(y)), log(var(y))), blr_negevidence, Phi = Phi, y = y,
             method = "BFGS")
  list(sigma_p2 = exp(o$par[1]), sigma_n2 = exp(o$par[2]))
}

## ---- CV runner for a feature function feat(df) -> design matrix -----------
cv_blr <- function(feat, label, hp = NULL, save_preds = NULL) {
  rs <- splits[splits$scheme == "random", ]; reps <- sort(unique(rs$rep_id))
  pa <- data.frame()
  for (r in reps) {
    idt <- rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"]
    it  <- model$CLUSTER_ID %in% idt
    tr  <- model[!it, ]; te <- model[it, ]
    Ptr <- feat(tr); Pte <- feat(te)
    yb  <- mean(tr$y_log10); yc <- tr$y_log10 - yb    # centre (GP has an intercept)
    h   <- if (is.null(hp)) blr_fit(Ptr, yc) else hp
    pr  <- blr_predict(Ptr, yc, Pte, h$sigma_p2, h$sigma_n2)
    pa  <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                                observed_ppm = te$cu_ppm,
                                predicted_ppm = 10^(pr$mean + yb)))
  }
  if (!is.null(save_preds))
    write.csv(pa, file.path(OUT_DIR, save_preds), row.names = FALSE)  # for 08_diagnostics.R
  m <- metrics(pa$observed_ppm, pa$predicted_ppm)
  cat(sprintf("%-26s RMSE(log10)=%.3f | MAE=%.1f | RMSE=%.1f ppm\n",
              label, m$rmse_log10, m$mae_ppm, m$rmse_ppm))
  data.frame(model = label, rmse_log10 = m$rmse_log10, mae_ppm = m$mae_ppm)
}

## ============ (A) degree-2 coordinate trend ================================
mx <- mean(model$X_km); my <- mean(model$Y_km)
feat_trend <- function(df) {
  x <- df$X_km - mx; y <- df$Y_km - my
  cbind(1, x, y, x^2, y^2, x * y)
}
cat("== (A) Bayesian linear regression, feature = coordinate trend ==\n")
resA <- cv_blr(feat_trend, "BLR trend (degree 2)")

## ============ (B) random Fourier features ~ Matern GP ======================
## Matern spectral density = multivariate t_{2nu}, scale (1/ell^2) I (verified:
## RFF kernel -> analytic Matern at ~1/sqrt(M)). Parameters from 02_fit_gp.R:
NU <- 1.5; ELL <- 0.301; SIG2 <- 0.158; NUGGET <- 0.313
draw_rff <- function(M, ell = ELL, nu = NU) {
  u <- rchisq(M, df = 2 * nu)                      # omega ~ multivariate t_{2nu},
  Z <- matrix(rnorm(M * 2), M, 2)                  # scale (1/ell^2) I
  list(W = (1 / ell) * sqrt(2 * nu / u) * Z,
       b = runif(M, 0, 2 * pi), M = M)
}
feat_rff <- function(df, rff, sig2 = SIG2) {
  S <- as.matrix(df[, c("X_km", "Y_km")])
  sqrt(2 * sig2 / rff$M) *
    cos(S %*% t(rff$W) + matrix(rff$b, nrow(S), rff$M, byrow = TRUE))
}
cat("\n== (B) random Fourier features (implied Matern kernel), sn2 = nugget ==\n")
set.seed(SEED)
resB <- data.frame()
for (M in c(50, 200, 1000)) {
  rff <- draw_rff(M)
  resB <- rbind(resB, cv_blr(function(df) feat_rff(df, rff),
                             sprintf("BLR RFF (M=%d)", M),
                             hp = list(sigma_p2 = 1, sigma_n2 = NUGGET),
                             save_preds = if (M == 1000) "rff_random_heldout_predictions.csv" else NULL))
}

## ---- self-check: does the RFF kernel converge to the analytic Matern? -----
matern32 <- function(D, sig2 = SIG2, ell = ELL) sig2 * (1 + sqrt(3) * D / ell) *
  exp(-sqrt(3) * D / ell)
set.seed(1); idx <- sample(nrow(model), 40)
Ktrue <- matern32(as.matrix(dist(as.matrix(model[idx, c("X_km", "Y_km")]))))
cat("\n== RFF kernel vs. analytic Matern (mean abs deviation) ==\n")
for (M in c(50, 200, 1000, 5000)) {
  Phi <- feat_rff(model[idx, ], draw_rff(M))
  cat(sprintf("M=%5d : mean|K_RFF - K_Matern| = %.4f\n", M, mean(abs(tcrossprod(Phi) - Ktrue))))
}

cat("\n== Summary (RMSE log10, pooled) ==\n")
cat("  Book model (A) trend       :", round(resA$rmse_log10, 3), "\n")
cat("  Book model (B) RFF M=1000  :", round(resB$rmse_log10[resB$model == "BLR RFF (M=1000)"], 3), "\n")
cat("  GP (Matern, intercept)     : 0.627   <- RFF should approach this\n")
cat("  IDW_log10                  : 0.662\n")
write.csv(rbind(resA, resB), file.path(OUT_DIR, "bayes_linreg_metrics.csv"), row.names = FALSE)

## ============ save prediction grids (analogous to 04_predict_grid.R) =======
## Fit both book models on all data and predict on the GRID_M grid
## (mean + predictive SD, like the GP).
source("functions/build_grid.R")
gpred <- build_grid(GRID_M)
ybar  <- mean(model$y_log10)                     # centre (as in the CV)
cat(sprintf("\nBook models: prediction on grid @ %g m (%d cells)\n", GRID_M, nrow(gpred)))

## (A) trend: hyperparameters via evidence on all data
Ptr_A <- feat_trend(model)
hpA   <- blr_fit(Ptr_A, model$y_log10 - ybar)
prA   <- blr_predict(Ptr_A, model$y_log10 - ybar, feat_trend(gpred), hpA$sigma_p2, hpA$sigma_n2)
gpred$trend_log10    <- prA$mean + ybar
gpred$trend_sd_log10 <- sqrt(prA$var)
gpred$trend_ppm      <- 10^(prA$mean + ybar)

## (B) RFF, larger M for a smoother, GP-nearer surface. sp2 = 1, sn2 = nugget.
## The grid is predicted in chunks so the feature matrix stays memory-bounded
## (n_chunk x M_GRID instead of the whole grid x M_GRID at once).
M_GRID <- 5000
set.seed(SEED); rffG <- draw_rff(M_GRID)
Ptr_B <- feat_rff(model, rffG)
A_B   <- crossprod(Ptr_B) / NUGGET + diag(M_GRID)          # sp2 = 1
R_B   <- chol(A_B)
mN_B  <- backsolve(R_B, forwardsolve(t(R_B),
                    crossprod(Ptr_B, model$y_log10 - ybar))) / NUGGET
nG <- nrow(gpred); mu <- numeric(nG); vv <- numeric(nG)
for (ix in split(seq_len(nG), ceiling(seq_len(nG) / 4000))) {
  Pc      <- feat_rff(gpred[ix, ], rffG)
  mu[ix]  <- as.numeric(Pc %*% mN_B)
  vv[ix]  <- colSums(forwardsolve(t(R_B), t(Pc))^2) + NUGGET
}
cat(sprintf("RFF grid surface computed with M=%d (chunked).\n", M_GRID))
gpred$rff_log10    <- mu + ybar
gpred$rff_sd_log10 <- sqrt(vv)
gpred$rff_ppm      <- 10^(mu + ybar)

grid_out <- gpred[, c("X", "Y",
                      "trend_log10", "trend_sd_log10", "trend_ppm",
                      "rff_log10",   "rff_sd_log10",   "rff_ppm")]
write.csv(grid_out, file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Grids saved -> %s\n",
            file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv")))
cat(sprintf("  trend ppm : min=%.1f median=%.1f max=%.1f\n",
            min(gpred$trend_ppm), median(gpred$trend_ppm), max(gpred$trend_ppm)))
cat(sprintf("  RFF   ppm : min=%.1f median=%.1f max=%.1f  (GP: 15.3 / 44.2 / 982.3)\n",
            min(gpred$rff_ppm), median(gpred$rff_ppm), max(gpred$rff_ppm)))
