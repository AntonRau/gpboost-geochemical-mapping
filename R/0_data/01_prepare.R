## 01_prepare.R -- reproduce the target FROM THE RAW CSV (data/raw/), write a full
## audit of all 956 localities (with cu_status + exclusion_reason) and the eligible
## model file, and verify the model against the demo bit-for-bit.

source("R/0_data/00_setup.R")
if (!requireNamespace("sf", quietly = TRUE))
  stop("sf missing -> install.packages('sf')  (for the CRS transform)")
if (!file.exists(RAW_CSV))
  stop("Raw CSV not found: ", RAW_CSV)

raw <- read.csv(RAW_CSV, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 956, !anyDuplicated(raw$CLUSTER_ID))

cu <- suppressWarnings(as.numeric(raw$CUPPM_S))     # value (NA if unparseable)
q  <- toupper(trimws(as.character(raw$CUPPM_SQ)))   # qualifier

## coordinates X,Y (EPSG:26911) -> WGS84, for the quadrangle test and lon/lat columns
ll <- sf::st_coordinates(sf::st_transform(
  sf::st_as_sf(data.frame(X = raw$X, Y = raw$Y), coords = c("X", "Y"), crs = 26911), 4326))
lon <- ll[, 1]; lat <- ll[, 2]
inside <- lon >= -117.500 & lon <= -117.375 & lat >= 40.875 & lat <= 41.000

## status classification (identical to the demo policy; later rules override earlier)
status <- rep("unknown_qualifier", nrow(raw))
status[q == ""]                          <- "unqualified"
status[q %in% c("L", "N", "L;N")]        <- "left_censored"     # below a lower limit
status[q == "G"]                         <- "right_censored"    # above an upper limit
status[q == "" & is.finite(cu) & cu <= 0] <- "nonpositive_unqualified"
status[!is.finite(cu)]                   <- "missing_or_invalid_value"

eligible <- status == "unqualified" & inside
exclusion_reason <- ifelse(eligible, "",
  paste0(ifelse(!inside, "outside_nominal_quadrangle; ", ""),
         ifelse(status == "unqualified", "", status)))

## target only where eligible
cu_ppm <- ifelse(eligible, cu, NA_real_)
log10_cu_ppm <- rep(NA_real_, nrow(raw))
log10_cu_ppm[eligible] <- log10(cu[eligible])

## --- full audit: all 956 localities, why each is kept or dropped -----------
audit <- data.frame(
  CLUSTER_ID = raw$CLUSTER_ID, X = raw$X, Y = raw$Y,
  N_SAMPLES = raw$N_SAMPLES, N_ESPEC_SAMPLES = raw$N_ESPEC_SAMPLES, LAB_IDS = raw$LAB_IDS,
  CUPPM_S = raw$CUPPM_S, CUPPM_SQ = raw$CUPPM_SQ,
  cu_reported_ppm = cu, cu_qualifier = q, cu_status = status,
  longitude = lon, latitude = lat, inside_quadrangle = inside,
  eligible = eligible, exclusion_reason = exclusion_reason,
  cu_ppm = cu_ppm, log10_cu_ppm = log10_cu_ppm,
  stringsAsFactors = FALSE)
write.csv(audit, file.path(PROC_DIR, "copper_audit.csv"), row.names = FALSE)

## console funnel
cat("Eligibility funnel over", nrow(raw), "localities:\n")
print(table(cu_status = status))
cat(sprintf("  inside quadrangle: %d | eligible target: %d\n", sum(inside), sum(eligible)))

## --- eligible model file (lean: target + coordinates) ---------------------
mdl <- audit[eligible, c("CLUSTER_ID", "X", "Y", "cu_ppm", "log10_cu_ppm")]
mdl <- mdl[order(mdl$CLUSTER_ID), ]

## --- verification against the demo -----------------------------------------
demo <- read.csv(file.path(DEMO_DIR, "data/processed/copper_model.csv"), check.names = FALSE)
demo <- demo[order(demo$CLUSTER_ID), ]
stopifnot(
  "same count"       = nrow(mdl) == nrow(demo),
  "same CLUSTER_IDs" = identical(as.integer(mdl$CLUSTER_ID), as.integer(demo$CLUSTER_ID)),
  "same cu_ppm"      = max(abs(mdl$cu_ppm - demo$cu_ppm)) < 1e-6,
  "same X"           = max(abs(mdl$X - demo$X)) < 1e-6,
  "same Y"           = max(abs(mdl$Y - demo$Y)) < 1e-6
)
cat("VERIFIED: reproduction from raw data == demo copper_model.csv\n")

write.csv(mdl, file.path(PROC_DIR, "copper_model.csv"), row.names = FALSE)
cat("Saved -> data/processed/copper_model.csv (902) and copper_audit.csv (956)\n")
