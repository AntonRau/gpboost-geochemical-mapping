## 01_prepare.R -- reproduce the TARGET element (00_setup.R: TARGET, default Cu) FROM THE RAW CSV
## (data/raw/), write a full audit of all 956 localities (status + exclusion_reason) and the
## eligible model file; for Cu, verify the model against the IDW demo bit-for-bit.
## Same eligibility policy for every element: unqualified, finite, > 0 and inside the quadrangle
## (qualifiers L / N = below a lower limit, G = above an upper limit -> excluded).
## The value is stored in ppm (percent elements x 10,000), so y_log10 = log10(ppm) for every target.
##
## Writes  data/processed/<TARGET>/model.csv   CLUSTER_ID, X, Y, y_ppm, y_log10 (eligible localities)
##         data/processed/<TARGET>/audit.csv   all 956 localities, why each is kept or dropped
##         data/processed/localities.csv       all localities inside the quadrangle (shared by the
##                                             targets: CV folds and covariate extraction)

source("R/0_data/00_setup.R")
if (!requireNamespace("sf", quietly = TRUE))
  stop("sf missing -> install.packages('sf')  (for the CRS transform)")
if (!file.exists(RAW_CSV))
  stop("Raw CSV not found: ", RAW_CSV)

raw <- read.csv(RAW_CSV, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 956, !anyDuplicated(raw$CLUSTER_ID),
          TG$col %in% names(raw), paste0(TG$col, "Q") %in% names(raw))

val <- suppressWarnings(as.numeric(raw[[TG$col]]))                # reported value (NA if unparseable)
q   <- toupper(trimws(as.character(raw[[paste0(TG$col, "Q")]])))  # qualifier

## coordinates X,Y (EPSG:26911) -> WGS84, for the quadrangle test and lon/lat columns
ll <- sf::st_coordinates(sf::st_transform(
  sf::st_as_sf(data.frame(X = raw$X, Y = raw$Y), coords = c("X", "Y"), crs = 26911), 4326))
lon <- ll[, 1]; lat <- ll[, 2]
inside <- lon >= -117.500 & lon <= -117.375 & lat >= 40.875 & lat <= 41.000

## status classification (identical to the demo policy; later rules override earlier)
status <- rep("unknown_qualifier", nrow(raw))
status[q == ""]                            <- "unqualified"
status[q %in% c("L", "N", "L;N")]          <- "left_censored"     # below a lower limit
status[q == "G"]                           <- "right_censored"    # above an upper limit
status[q == "" & is.finite(val) & val <= 0] <- "nonpositive_unqualified"
status[!is.finite(val)]                    <- "missing_or_invalid_value"

eligible <- status == "unqualified" & inside
exclusion_reason <- ifelse(eligible, "",
  paste0(ifelse(!inside, "outside_nominal_quadrangle; ", ""),
         ifelse(status == "unqualified", "", status)))

## target only where eligible, in ppm
y_ppm   <- ifelse(eligible, val * TG$to_ppm, NA_real_)
y_log10 <- ifelse(eligible, log10(val * TG$to_ppm), NA_real_)

## --- full audit: all 956 localities, why each is kept or dropped -----------
audit <- data.frame(
  CLUSTER_ID = raw$CLUSTER_ID, X = raw$X, Y = raw$Y,
  N_SAMPLES = raw$N_SAMPLES, N_ESPEC_SAMPLES = raw$N_ESPEC_SAMPLES, LAB_IDS = raw$LAB_IDS,
  raw_value = raw[[TG$col]], raw_qualifier = raw[[paste0(TG$col, "Q")]],
  reported_value = val, reported_unit = TG$unit, qualifier = q, status = status,
  longitude = lon, latitude = lat, inside_quadrangle = inside,
  eligible = eligible, exclusion_reason = exclusion_reason,
  y_ppm = y_ppm, y_log10 = y_log10,
  stringsAsFactors = FALSE)
## Atomic writes: to a temporary file in the same folder, then renamed over the target. Jobs that start together all
## rewrite these files (localities.csv is shared by every target and sensor) while the others read them; with a plain
## write.csv a reader can hit the moment the file is empty ("no lines available in input", Euler 16 Nov).
write_atomic <- function(x, path) {
  tmp <- sprintf("%s.tmp%d", path, Sys.getpid())
  write.csv(x, tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) { file.copy(tmp, path, overwrite = TRUE); unlink(tmp) }   # rename refused (file lock)
}
write_atomic(audit, file.path(TPROC_DIR, "audit.csv"))

## console funnel
cat(sprintf("Eligibility funnel for %s (%s) over %d localities:\n", TARGET, TG$col, nrow(raw)))
print(table(status = status))
cat(sprintf("  inside quadrangle: %d | eligible target: %d\n", sum(inside), sum(eligible)))

## --- eligible model file (lean: target + coordinates) ---------------------
mdl <- audit[eligible, c("CLUSTER_ID", "X", "Y", "y_ppm", "y_log10")]
mdl <- mdl[order(mdl$CLUSTER_ID), ]

## --- shared: every locality inside the quadrangle (CV folds + covariates for all targets) ----
loc_all <- data.frame(CLUSTER_ID = raw$CLUSTER_ID, X = raw$X, Y = raw$Y)[inside & is.finite(raw$X) & is.finite(raw$Y), ]
write_atomic(loc_all[order(loc_all$CLUSTER_ID), ], file.path(PROC_DIR, "localities.csv"))

## --- verification against the demo (copper only) -----------------------------
if (TARGET == "Cu") {
  demo <- read.csv(file.path(DEMO_DIR, "data/processed/copper_model.csv"), check.names = FALSE)
  demo <- demo[order(demo$CLUSTER_ID), ]
  stopifnot(
    "same count"       = nrow(mdl) == nrow(demo),
    "same CLUSTER_IDs" = identical(as.integer(mdl$CLUSTER_ID), as.integer(demo$CLUSTER_ID)),
    "same cu_ppm"      = max(abs(mdl$y_ppm - demo$cu_ppm)) < 1e-6,
    "same X"           = max(abs(mdl$X - demo$X)) < 1e-6,
    "same Y"           = max(abs(mdl$Y - demo$Y)) < 1e-6
  )
  cat("VERIFIED: reproduction from raw data == demo copper_model.csv\n")
}

write_atomic(mdl, file.path(TPROC_DIR, "model.csv"))
cat(sprintf("Saved -> data/processed/%s/model.csv (%d) and audit.csv (%d); data/processed/localities.csv (%d)\n",
            TARGET, nrow(mdl), nrow(audit), nrow(loc_all)))
