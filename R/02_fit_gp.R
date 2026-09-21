## 02_fit_gp.R -- Ein GP auf ALLEN eligiblen Lokalitaeten (Parameter-Schaetzung).
## Zeigt die geschaetzten Kovarianzparameter (Varianz, Range, Nugget) und beta.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])
y      <- model$y_log10

## Start: linearer Mittelwert = nur Intercept. Spaeter: make_X(model, c("s2_07", ...)).
X <- make_X(model)

gp <- fit_gp(coords, y, X)

cat("\n===== summary(gp) =====\n")
summary(gp, std_err = TRUE)       # Sigma^2 (Marginalvarianz), Range, Nugget, beta +- SE

cat("\n===== geschaetzte Kovarianzparameter (mit Std.-Fehler) =====\n")
print(gp$get_cov_pars(std_err = TRUE))

saveRDS(gp, file.path(OUT_DIR, "gp_fit_full_intercept.rds"))
cat("\nModell gespeichert ->", file.path(OUT_DIR, "gp_fit_full_intercept.rds"), "\n")
