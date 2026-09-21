## 07_bayes_linreg.R -- Das Buch-Modell: Bayes'sche lineare Regression (weight space).
##   f(x) = phi(x)^T w,  w ~ N(0, sigma_p2 I),  y = f(x) + eps,  eps ~ N(0, sigma_n2).
## (A) quadratischer Koordinaten-Trend (endlicher Rang; Hyperparameter per Evidenz).
## (B) Random Fourier Features -> impliziter Kernel approximiert den Matern-GP.
## Gleiche random-Folds wie IDW/GP -> direkt vergleichbar.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

## ---- geschlossene Form (Rasmussen & Williams, Gl. 2.11-2.12) --------------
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

## negative log-Evidenz (Bishop 3.5.1) zur ML-Schaetzung von (sp2, sn2)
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

## ---- CV-Runner fuer eine Feature-Funktion feat(df) -> Design-Matrix -------
cv_blr <- function(feat, label, hp = NULL, save_preds = NULL) {
  rs <- splits[splits$scheme == "random", ]; reps <- sort(unique(rs$rep_id))
  pa <- data.frame()
  for (r in reps) {
    idt <- rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"]
    it  <- model$CLUSTER_ID %in% idt
    tr  <- model[!it, ]; te <- model[it, ]
    Ptr <- feat(tr); Pte <- feat(te)
    yb  <- mean(tr$y_log10); yc <- tr$y_log10 - yb    # zentrieren (GP hat Intercept)
    h   <- if (is.null(hp)) blr_fit(Ptr, yc) else hp
    pr  <- blr_predict(Ptr, yc, Pte, h$sigma_p2, h$sigma_n2)
    pa  <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                                observed_ppm = te$cu_ppm,
                                predicted_ppm = 10^(pr$mean + yb)))
  }
  if (!is.null(save_preds))
    write.csv(pa, file.path(OUT_DIR, save_preds), row.names = FALSE)  # fuer 08_diagnostics.R
  m <- metrics(pa$observed_ppm, pa$predicted_ppm)
  cat(sprintf("%-26s RMSE(log10)=%.3f | MAE=%.1f | RMSE=%.1f ppm\n",
              label, m$rmse_log10, m$mae_ppm, m$rmse_ppm))
  data.frame(model = label, rmse_log10 = m$rmse_log10, mae_ppm = m$mae_ppm)
}

## ============ (A) quadratischer Koordinaten-Trend ==========================
mx <- mean(model$X_km); my <- mean(model$Y_km)
feat_trend <- function(df) {
  x <- df$X_km - mx; y <- df$Y_km - my
  cbind(1, x, y, x^2, y^2, x * y)
}
cat("== (A) Bayes'sche lineare Regression, Feature = Koordinaten-Trend ==\n")
resA <- cv_blr(feat_trend, "BLR Trend (Grad 2)")

## ============ (B) Random Fourier Features ~ Matern-GP ======================
## Matern-Spektraldichte = multivariate t_{2nu}, Skala (1/ell^2) I (verifiziert:
## RFF-Kernel -> analytischer Matern mit ~1/sqrt(M)). Parameter aus 02_fit_gp.R:
NU <- 1.5; ELL <- 0.301; SIG2 <- 0.158; NUGGET <- 0.313
draw_rff <- function(M, ell = ELL, nu = NU) {
  u <- rchisq(M, df = 2 * nu)                      # omega ~ multivariate t_{2nu},
  Z <- matrix(rnorm(M * 2), M, 2)                  # Skala (1/ell^2) I
  list(W = (1 / ell) * sqrt(2 * nu / u) * Z,
       b = runif(M, 0, 2 * pi), M = M)
}
feat_rff <- function(df, rff, sig2 = SIG2) {
  S <- as.matrix(df[, c("X_km", "Y_km")])
  sqrt(2 * sig2 / rff$M) *
    cos(S %*% t(rff$W) + matrix(rff$b, nrow(S), rff$M, byrow = TRUE))
}
cat("\n== (B) Random Fourier Features (impliziter Matern-Kernel), sn2 = Nugget ==\n")
set.seed(SEED)
resB <- data.frame()
for (M in c(50, 200, 1000)) {
  rff <- draw_rff(M)
  resB <- rbind(resB, cv_blr(function(df) feat_rff(df, rff),
                             sprintf("BLR RFF (M=%d)", M),
                             hp = list(sigma_p2 = 1, sigma_n2 = NUGGET),
                             save_preds = if (M == 1000) "rff_random_heldout_predictions.csv" else NULL))
}

## ---- Selbstcheck: konvergiert der RFF-Kernel gegen den analytischen Matern?
matern32 <- function(D, sig2 = SIG2, ell = ELL) sig2 * (1 + sqrt(3) * D / ell) *
  exp(-sqrt(3) * D / ell)
set.seed(1); idx <- sample(nrow(model), 40)
Ktrue <- matern32(as.matrix(dist(as.matrix(model[idx, c("X_km", "Y_km")]))))
cat("\n== RFF-Kernel vs. analytischer Matern (mittlere abs. Abweichung) ==\n")
for (M in c(50, 200, 1000, 5000)) {
  Phi <- feat_rff(model[idx, ], draw_rff(M))
  cat(sprintf("M=%5d : mean|K_RFF - K_Matern| = %.4f\n", M, mean(abs(tcrossprod(Phi) - Ktrue))))
}

cat("\n== Einordnung (RMSE log10, gepoolt) ==\n")
cat("  Buch-Modell (A) Trend      :", round(resA$rmse_log10, 3), "\n")
cat("  Buch-Modell (B) RFF M=1000 :", round(resB$rmse_log10[resB$model == "BLR RFF (M=1000)"], 3), "\n")
cat("  GP (Matern, intercept)     : 0.627   <- RFF sollte sich dem annaehern\n")
cat("  IDW_log10                  : 0.662\n")
write.csv(rbind(resA, resB), file.path(OUT_DIR, "bayes_linreg_metrics.csv"), row.names = FALSE)

## ============ Vorhersage-Grids abspeichern (analog zu 04_predict_grid.R) ====
## Beide Buch-Modelle auf allen Daten fitten und auf dem GRID_M-Grid vorhersagen
## (Mittel + Praediktions-SD, wie beim GP).
source("functions/build_grid.R")
gpred <- build_grid(GRID_M)
ybar  <- mean(model$y_log10)                     # zentrieren (wie in der CV)
cat(sprintf("\nBuch-Modelle: Vorhersage auf Grid @ %g m (%d Zellen)\n", GRID_M, nrow(gpred)))

## (A) Trend: Hyperparameter per Evidenz auf allen Daten
Ptr_A <- feat_trend(model)
hpA   <- blr_fit(Ptr_A, model$y_log10 - ybar)
prA   <- blr_predict(Ptr_A, model$y_log10 - ybar, feat_trend(gpred), hpA$sigma_p2, hpA$sigma_n2)
gpred$trend_log10    <- prA$mean + ybar
gpred$trend_sd_log10 <- sqrt(prA$var)
gpred$trend_ppm      <- 10^(prA$mean + ybar)

## (B) RFF (M=1000, sn2 = Nugget) -- sollte die GP-Flaeche approximieren
set.seed(SEED); rffG <- draw_rff(1000)
Ptr_B <- feat_rff(model, rffG)
prB   <- blr_predict(Ptr_B, model$y_log10 - ybar, feat_rff(gpred, rffG), 1, NUGGET)
gpred$rff_log10    <- prB$mean + ybar
gpred$rff_sd_log10 <- sqrt(prB$var)
gpred$rff_ppm      <- 10^(prB$mean + ybar)

grid_out <- gpred[, c("X", "Y",
                      "trend_log10", "trend_sd_log10", "trend_ppm",
                      "rff_log10",   "rff_sd_log10",   "rff_ppm")]
write.csv(grid_out, file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Grids gespeichert -> %s\n",
            file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv")))
cat(sprintf("  Trend ppm : min=%.1f median=%.1f max=%.1f\n",
            min(gpred$trend_ppm), median(gpred$trend_ppm), max(gpred$trend_ppm)))
cat(sprintf("  RFF   ppm : min=%.1f median=%.1f max=%.1f  (GP: 15.3 / 44.2 / 982.3)\n",
            min(gpred$rff_ppm), median(gpred$rff_ppm), max(gpred$rff_ppm)))
