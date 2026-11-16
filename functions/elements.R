## elements.R -- the co-located E-spec elements as features (shared by 30 and 40).
## elements_data(model) returns
##   me          model localities + the selected element columns (same rows/order as model)
##   ELEM, SYM   selected raw column names and their element symbols (e.g. "VPPM_S" -> "V")
##   ftree(df)   feature matrix for the trees: coordinates + RAW element values (0 = below DL)
##   lin_stats(tr), Xlin(df, st)
##               linear-mean design: intercept + standardised log10 elements (below DL -> half
##               the smallest positive value; standardisation from the TRAINING rows; NA -> 0)
## Selection: every (PPM|PCT)_S column except the TARGET (00_setup.R; for Fe / Ca / Ni, Cu is a feature) with >= min_finite finite values at the
## modelled localities and >= min_levels distinct values (E-spec is semi-quantitative).
## ASSUMPTION of every model using these: the elements are KNOWN at the prediction point.
##
## ELEMENTS_COV (set BEFORE source(), or as environment variable; default FALSE): TRUE adds the terrain + spectral
## covariates of the run's sensor (COV_ALL, functions/covariates.R) to the element features, so that EVERY element
## model of 19 / 19c / 30 / 40 / 50 becomes "elements + covariates" without any other change:
##   ftree(df)  coordinates + raw elements + raw covariates (NA kept for the boosters; RF: median, functions/rf.R)
##   Xlin(df)   intercept + standardised log10 elements + standardised covariates (NA -> 0, as make_Xcov)
## Question it answers: do the covariates add anything once the chemistry of the same sample is known?
## Such a run needs its own folder, OUT_SUFFIX <- "elcov" (-> output[_nu..][_aviris]_elcov/), where the models keep
## their names ("GPBoost + elements", caches gpboost_elements_*, files elements_*): the FOLDER says that the
## covariates are in. elements_data() stops if switch and folder disagree. On Euler: R/tools/elcov_run.sh.
elements_cov_on <- function() {
  v <- if (exists("ELEMENTS_COV")) ELEMENTS_COV else Sys.getenv("ELEMENTS_COV", "FALSE")
  isTRUE(v) || toupper(as.character(v)[1]) %in% c("TRUE", "T", "1")
}
elements_data <- function(model, raw_csv = RAW_CSV, min_finite = 0.90, min_levels = 3L) {
  esp  <- utils::read.csv(raw_csv, check.names = FALSE)
  cand <- setdiff(grep("(PPM|PCT)_S$", names(esp), value = TRUE), TG$col)
  me   <- merge(model, esp[, c("CLUSTER_ID", cand)], by = "CLUSTER_ID", sort = FALSE)
  me   <- me[order(me$CLUSTER_ID), ]
  for (c in cand) me[[c]] <- suppressWarnings(as.numeric(me[[c]]))
  keep <- vapply(cand, function(c) { x <- me[[c]]
    mean(is.finite(x)) >= min_finite && length(unique(x[is.finite(x)])) >= min_levels }, logical(1))
  ELEM <- cand[keep]
  esym <- function(col) { p <- sub("(PPM|PCT)_S$", "", col)
    if (nchar(p) == 1) p else paste0(substr(p, 1, 1), tolower(substring(p, 2))) }
  SYM  <- setNames(vapply(ELEM, esym, ""), ELEM)
  half_min <- vapply(ELEM, function(c) { x <- me[[c]]; mp <- suppressWarnings(min(x[x > 0 & is.finite(x)]))
    if (is.finite(mp)) mp / 2 else 1 }, numeric(1))
  ftree <- function(df) { X <- cbind(as.matrix(df[, c("X_km", "Y_km")]), as.matrix(df[, ELEM]))
    colnames(X) <- c("X_km", "Y_km", SYM); X }
  Llog <- function(df) { Z <- as.matrix(df[, ELEM])
    for (j in seq_along(ELEM)) Z[, j] <- log10(pmax(Z[, j], half_min[j]))
    Z }
  lin_stats <- function(tr) { Z <- Llog(tr)
    list(center = colMeans(Z, na.rm = TRUE), scale = pmax(apply(Z, 2, sd, na.rm = TRUE), 1e-8)) }
  Xlin <- function(df, st) { Z <- sweep(sweep(Llog(df), 2, st$center, "-"), 2, st$scale, "/")
    Z[!is.finite(Z)] <- 0; X <- cbind(intercept = 1, Z); storage.mode(X) <- "double"; X }
  el_folder <- exists("OUT_BASE") && grepl("elcov", basename(OUT_BASE))
  Sys.setenv(ELEMENTS_COV = if (elements_cov_on()) "TRUE" else "FALSE")   # PSOCK workers (nested_prefill) inherit the switch
  if (!elements_cov_on()) {
    if (el_folder) stop(basename(OUT_BASE), " holds elements + covariates models: set ELEMENTS_COV <- TRUE (or use another folder)")
    return(list(me = me, ELEM = ELEM, SYM = SYM, ftree = ftree, lin_stats = lin_stats, Xlin = Xlin))
  }
  ## ---- elements + covariates (ELEMENTS_COV) ----------------------------------------------------------
  if (!el_folder) stop("ELEMENTS_COV = TRUE needs its own output folder: set OUT_SUFFIX <- \"elcov\" before source()")
  if (!exists("add_cov_localities")) source("functions/covariates.R")
  mec <- add_cov_localities(me)                                    # + COV_ALL, rows ordered by CLUSTER_ID as me
  stopifnot(identical(mec$CLUSTER_ID, me$CLUSTER_ID))
  cov <- COV_ALL
  ftree_c <- function(df) { X <- cbind(ftree(df), as.matrix(df[, cov, drop = FALSE]))
    colnames(X) <- c("X_km", "Y_km", SYM, cov); X }
  lin_stats_c <- function(tr) list(el = lin_stats(tr), cov = cov_stats(tr, cov))
  Xlin_c <- function(df, st) { X <- cbind(Xlin(df, st$el), make_Xcov(df, st$cov$center, st$cov$scale, cov)[, -1, drop = FALSE])
    storage.mode(X) <- "double"; X }
  cat(sprintf("ELEMENTS_COV: element models with %d elements + %d covariates (%s)\n", length(ELEM), length(cov), basename(OUT_BASE)))
  list(me = mec, ELEM = ELEM, SYM = SYM, ftree = ftree_c, lin_stats = lin_stats_c, Xlin = Xlin_c, COV = cov)
}

## prediction vector from a gpboost predict() result (plain boosting may return a vector or a list)
pred_vec <- function(p) as.numeric(if (is.list(p)) (if (!is.null(p$response_mean)) p$response_mean else p[[1]]) else p)

## ---- kriged neighbour Cu as a FEATURE (for "Boosting + elements + kriged Cu") -------------
## A Matern-3/2 GP with intercept (= the GP of 12) is fitted on the TRAINING rows; then
##   train rows: LEAVE-ONE-OUT kriging prediction (each point predicted from all OTHER training
##               points; closed form mu_i = y_i - [K^-1 r]_i / [K^-1]_ii) -> no self-leakage
##   new rows  : ordinary GP prediction from all training points (gpboost's own predict)
## The point's own Cu is therefore NEVER in its feature. The closed form needs the kernel
## parametrisation; it is checked against gpboost's prediction on the new rows (both common
## Matern-3/2 parametrisations are tried), with an inner-K-fold refit fallback.
## Needs fit_gp(), make_X() (gp_helpers.R). Returns list(tr = numeric, te = numeric).
krige_feature <- function(tr, te, inner_k = 10L, seed = 42L) {
  co_tr <- as.matrix(tr[, c("X_km", "Y_km")]); co_te <- as.matrix(te[, c("X_km", "Y_km")])
  gp <- fit_gp(co_tr, tr$y_log10, make_X(tr))
  chk <- if (nrow(te)) te else tr          # rows used to verify the kernel parametrisation
  co_ck <- as.matrix(chk[, c("X_km", "Y_km")])
  ref <- as.numeric(predict(gp, gp_coords_pred = co_ck, X_pred = make_X(chk),
                            predict_var = FALSE, predict_response = TRUE)$mu)
  cp <- gp$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]
  nm <- names(cp)
  nug <- as.numeric(cp[grepl("error", nm, ignore.case = TRUE)][1])
  s2  <- as.numeric(cp[grepl("var", nm, ignore.case = TRUE) & !grepl("error", nm, ignore.case = TRUE)][1])
  rho <- as.numeric(cp[grepl("range", nm, ignore.case = TRUE)][1])
  b0  <- as.numeric(gp$get_coef())[1]
  m32 <- function(D, alt) { a <- if (alt) D / rho else sqrt(3) * D / rho; (1 + a) * exp(-a) }
  Dtr <- as.matrix(stats::dist(co_tr))
  Dck <- sqrt(outer(co_ck[, 1], co_tr[, 1], "-")^2 + outer(co_ck[, 2], co_tr[, 2], "-")^2)
  res <- tr$y_log10 - b0
  for (alt in c(FALSE, TRUE)) {
    Ki <- tryCatch(solve(s2 * m32(Dtr, alt) + diag(nug, nrow(tr))), error = function(e) NULL)
    if (is.null(Ki) || !all(is.finite(c(s2, rho, nug, b0)))) break
    a  <- as.numeric(Ki %*% res)
    ok <- max(abs(b0 + s2 * (m32(Dck, alt) %*% a) - ref)) < 1e-3 * stats::sd(tr$y_log10)
    if (ok) return(list(tr = tr$y_log10 - a / diag(Ki), te = if (nrow(te)) ref else numeric(0)))
  }
  ## fallback: inner K-fold out-of-fold kriging with gpboost refits (slower, same idea)
  message("krige_feature: closed-form LOO did not match gpboost -> inner ", inner_k, "-fold fallback")
  set.seed(seed); k <- sample(rep_len(seq_len(inner_k), nrow(tr))); oof <- numeric(nrow(tr))
  for (j in seq_len(inner_k)) { a <- tr[k != j, ]; b <- tr[k == j, ]
    g <- fit_gp(as.matrix(a[, c("X_km", "Y_km")]), a$y_log10, make_X(a))
    oof[k == j] <- as.numeric(predict(g, gp_coords_pred = as.matrix(b[, c("X_km", "Y_km")]), X_pred = make_X(b),
                                      predict_var = FALSE, predict_response = TRUE)$mu) }
  list(tr = oof, te = if (nrow(te)) ref else numeric(0))
}
