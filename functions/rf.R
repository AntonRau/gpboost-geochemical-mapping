## rf.R -- random forests (ranger) WITHOUT and WITH a GP: baselines next to boosting / GPBoost.
##   RF        forest on the same features as the boosting models: coordinates ("coords"),
##             coordinates + covariate PCs ("cov", PCA fitted on the training rows) or
##             coordinates + co-located elements ("elements"; missing values -> training median)
##   RF + GP   residual kriging: a Matern GP (intercept + GP, nu = MATERN_SHAPE as the other GP models,
##             fit_gp) is fitted to the forest's OUT-OF-BAG residuals r_i = y_i - RF_oob(x_i); prediction
##             = RF(x*) + kriged residual at s*. OOB, not in-bag, residuals: a forest fits its own
##             training points closely, so in-bag residuals are near zero and the GP would learn nothing.
##             Same idea as GPBoost (trees + GP added), but the two parts are fitted one after the other.
## Quantiles:
##   RF (QRF)         quantile regression forest (Meinshausen 2006, ranger quantreg): quantiles of the
##                    training responses in the leaves; one forest per tau with its own tuned config
##   RF + GP (Gauss)  mu = RF + kriged residual, q = mu + qnorm(tau) * predictive SD of the residual GP
##                    (incl. nugget; the OOB residuals already contain the forest's error)
##   conformal        mean + quantiles of out-of-fold residuals (inner folds), as for boosting
## Tuning (nested: per outer fold, on its training rows only) over rf_grid(): mtry x min.node.size x
## sample.fraction (sampling without replacement), RF_NTREE trees. Validation on inner folds of the SAME scheme
## as the outer fold, as for the boosted models (rf_folds below):
##   random outer folds, full-data fit   INNER_K random folds of the training rows
##   k-means outer folds                 inner k-means folds of the training rows
## (Until 19 Nov 2026 random folds and full-data fits were validated on the out-of-bag predictions, tune_rf with
## folds = NULL. An out-of-bag score averages only the trees that did not draw a row -- about 250 of 500 at
## sample.fraction 0.5, 100 at 0.8 -- so it penalises the larger sample fraction; such cached configs are
## re-tuned, cache_ok in tuning.R.)
## One pass scores every candidate for the mean (L2) AND each tau (pinball) -> list(mean, lo, hi);
## RF + GP uses the mean config. Cache: nested_cfg("rf_<key>", ...), shared by 19c, 40, nested_prefill.
## Needs: ranger, gp_helpers.R (fit_gp), tuning.R (nogp_features), 00_setup.R (SEED, MATERN_SHAPE).

if (!requireNamespace("ranger", quietly = TRUE)) stop("ranger missing -> install.packages('ranger')")
if (!exists("RF_NTREE"))   RF_NTREE   <- 500L
if (!exists("RF_THREADS")) RF_THREADS <- NULL      # NULL = all cores; 1 in the parallel prefill workers
RF_TAU <- c(lo = 0.25, hi = 0.75)

## candidate grid for p features (<= 24 candidates, all evaluated)
rf_grid <- function(p) expand.grid(
  mtry            = unique(pmax(1L, pmin(p, as.integer(round(p * c(1/3, 2/3, 1)))))),
  min.node.size   = c(5L, 10L, 20L, 50L),
  sample.fraction = c(0.5, 0.8), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

## features: list(ctx(tr), X(df, ctx)); NAs (elements) -> training-fold median of the column
rf_features <- function(key, features = "pca", n_pc = 3L, el = NULL) {
  base <- if (identical(key, "elements")) list(ctx = function(tr) NULL, X = function(d, ctx) el$ftree(d))
          else nogp_features(key, features, n_pc)
  list(ctx = function(tr) { c0 <- base$ctx(tr); X <- base$X(tr, c0)
                            med <- apply(X, 2, function(v) if (any(is.finite(v))) median(v[is.finite(v)]) else 0)
                            list(base = c0, med = med) },
       X = function(d, ctx) { X <- base$X(d, ctx$base); storage.mode(X) <- "double"
                              for (j in seq_len(ncol(X))) X[!is.finite(X[, j]), j] <- ctx$med[j]
                              X })
}

rf_fit <- function(X, y, cfg, quantreg = FALSE)
  ranger::ranger(x = X, y = y, num.trees = RF_NTREE, mtry = as.integer(cfg$mtry),
                 min.node.size = as.integer(cfg$min.node.size), sample.fraction = cfg$sample.fraction,
                 replace = FALSE, quantreg = quantreg, keep.inbag = quantreg,
                 num.threads = RF_THREADS, seed = SEED)
## OOB mean of a fitted forest (in-bag prediction for the rare row that is never out of bag)
rf_oob <- function(f, X) { p <- f$predictions; bad <- !is.finite(p)
  if (any(bad)) p[bad] <- predict(f, X[bad, , drop = FALSE])$predictions; p }
.pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## inner validation folds of a forest tuning on rows tr: the same scheme as the outer fold ("full" = random)
rf_folds <- function(tr, scheme) inner_folds(tr, if (identical(scheme, "kmeans")) "kmeans" else "random")
## nested tuning on the training rows tr; folds = list of inner test-index vectors (rf_folds); NULL -> out-of-bag
## (not used by the pipeline any more, see the header)
tune_rf <- function(fx, tr, taus = RF_TAU, folds = NULL) {
  ctx <- fx$ctx(tr); X <- fx$X(tr, ctx); y <- tr$y_log10; G <- rf_grid(ncol(X))
  sc <- t(vapply(seq_len(nrow(G)), function(g) {
    cf <- G[g, ]
    if (is.null(folds)) {
      f <- rf_fit(X, y, cf, quantreg = TRUE); yy <- y; mu <- rf_oob(f, X)
      q <- predict(f, type = "quantiles", quantiles = unname(taus))$predictions
    } else {
      yy <- mu <- numeric(0); q <- NULL
      for (i in folds) {
        f  <- rf_fit(X[-i, , drop = FALSE], y[-i], cf, quantreg = TRUE)
        yy <- c(yy, y[i]); mu <- c(mu, predict(f, X[i, , drop = FALSE])$predictions)
        q  <- rbind(q, predict(f, X[i, , drop = FALSE], type = "quantiles", quantiles = unname(taus))$predictions)
      }
    }
    ok <- is.finite(q[, 1]) & is.finite(q[, 2])
    c(mean = mean((yy - mu)^2), lo = .pinball(yy[ok], q[ok, 1], taus[[1]]), hi = .pinball(yy[ok], q[ok, 2], taus[[2]]))
  }, numeric(3)))
  pick <- function(k) { b <- which.min(sc[, k]); c(as.list(G[b, ]), list(score = unname(sc[b, k]))) }
  list(mean = pick("mean"), lo = pick("lo"), hi = pick("hi"), n_candidates = nrow(G),
       validation = if (is.null(folds)) "oob" else sprintf("%d inner folds", length(folds)))
}

## RF: mean prediction (log10) at df, forest fitted on tr with the tuned mean config
pred_rf <- function(fx, tr, df, cfg) { ctx <- fx$ctx(tr)
  as.numeric(predict(rf_fit(fx$X(tr, ctx), tr$y_log10, cfg$mean), fx$X(df, ctx))$predictions) }
## QRF: list(lo, hi), one forest per tau with its own config
pred_qrf <- function(fx, tr, df, cfg, taus = RF_TAU) { ctx <- fx$ctx(tr); Xtr <- fx$X(tr, ctx); Xd <- fx$X(df, ctx)
  setNames(lapply(names(taus), function(nm) {
    f <- rf_fit(Xtr, tr$y_log10, cfg[[nm]], quantreg = TRUE)
    as.numeric(predict(f, Xd, type = "quantiles", quantiles = taus[[nm]])$predictions[, 1]) }), names(taus)) }
## RF + GP (residual kriging of the OOB residuals): mean (log10), with var = TRUE also the GP's SD
pred_rfgp <- function(fx, tr, df, cfg, var = FALSE) {
  ctx <- fx$ctx(tr); Xtr <- fx$X(tr, ctx); xy <- function(d) as.matrix(d[, c("X_km", "Y_km")])
  f  <- rf_fit(Xtr, tr$y_log10, cfg$mean)
  gp <- fit_gp(xy(tr), tr$y_log10 - rf_oob(f, Xtr), make_X(tr))          # intercept + Matern GP
  p  <- predict(gp, gp_coords_pred = xy(df), X_pred = make_X(df), predict_var = var, predict_response = TRUE)
  mu <- as.numeric(predict(f, fx$X(df, ctx))$predictions) + as.numeric(p$mu)
  if (var) list(mu = mu, sd = sqrt(pmax(as.numeric(p$var), 0))) else mu
}
