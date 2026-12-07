# =============================================================================
# MPCS — RESAMPLING STABILITY OF THE OPTIMAL NODE (Section 3.5)
# =============================================================================
# Builds the pooled sample of the six southern regions from the ENDES 2024
# microdata and quantifies how often the first-ranked Module 1 node is
# recovered in bootstrap samples of regional size (n = 1,200).
#
# Design (as reported in Section 3.5 of the manuscript):
#   - Reference: correlation structure of the 13 Module 1 variables on the
#     pooled sample (n = 7,206).
#   - 1,000 bootstrap resamples of n = 1,200 at each threshold.
#   - Metrics: recovery of the reference node, presence of the reference node
#     among the three highest-impact nodes, and Spearman correlation between
#     the bootstrap and reference impact vectors.
#
# The data derivation is reused from MPCS_SUR_COMPARATIVO.R so that the
# variables, recoding and impact index are identical to Tables 2 and 6-10.
#
# Output: MPCS_bootstrap_stability.csv
# =============================================================================

# --- PACKAGES ---
paquetes <- c("haven", "dplyr", "tidyr", "igraph")
for (p in paquetes) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(haven); library(dplyr); library(tidyr); library(igraph)

# --- CONFIGURATION ---
ruta_csalud <- "data/CSALUD01_2024.dta"
ruta_rech0  <- "data/RECH0_2024.dta"
script_principal <- "MPCS_SUR_COMPARATIVO.R"

if (!file.exists(ruta_csalud)) ruta_csalud <- file.choose()
if (!file.exists(ruta_rech0))  ruta_rech0  <- file.choose()

# --- REUSE THE DATA DERIVATION OF THE MAIN SCRIPT ---
# Evaluate the header (packages, configuration and helper functions) up to the
# data-loading step; this guarantees the same recoding as the main analysis.
if (!file.exists(script_principal)) {
  stop("Place A_estabilidad_real.R next to MPCS_SUR_COMPARATIVO.R")
}
src <- readLines(script_principal, warn = FALSE, encoding = "UTF-8")
corte <- grep("^# STEP 1: LOAD DATA", src)[1]
if (is.na(corte)) stop("Data-loading marker not found in MPCS_SUR_COMPARATIVO.R")
eval(parse(text = src[1:(corte - 1)]), envir = globalenv())

df_raw <- read_dta(ruta_csalud) %>%
  left_join(read_dta(ruta_rech0) %>% select(HHID, HV023), by = "HHID")

cat("\n=== BUILDING THE POOLED SAMPLE ===\n")
pooled <- do.call(rbind, lapply(regiones_sur, function(r) {
  procesar_region(df_raw, r$codigo, r$nombre, horizonte = 10,
                  generar_graficos = FALSE, verbose = FALSE)$df
}))
cat(sprintf("Pooled sample: n = %d\n", nrow(pooled)))

vars_grafo <- c("Dx_HTA", "Dx_DM", "Adh_farma", "HTA_medida", "IMC",
                "Obesidad_abd", "Acceso_salud", "Fuma", "Alcohol",
                "Dieta_sana", "Depresion_bin", "Educ_alta", "Tiene_seguro")

# --- IMPACT INDEX (identical to Module 1 of MPCS_SUR_COMPARATIVO.R) ---
impacto_nodos <- function(mat_cor, umbral, vars, w_centr = 0.60, w_grado = 0.40) {
  mat_cor[is.na(mat_cor)] <- 0
  idx <- which(abs(mat_cor) > umbral & mat_cor != 1, arr.ind = TRUE)
  out <- setNames(rep(0, length(vars)), vars)
  if (nrow(idx) == 0) return(out)
  idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
  if (nrow(idx) == 0) return(out)
  edges <- data.frame(from = rownames(mat_cor)[idx[, 1]],
                      to   = colnames(mat_cor)[idx[, 2]])
  g <- graph_from_data_frame(edges, directed = FALSE)
  if (vcount(g) < 2) return(out)
  grado_max <- max(degree(g))
  centr <- data.frame(Variable = V(g)$name, Grado = degree(g),
                      Intermediacion = betweenness(g, normalized = FALSE))
  n_nodos <- vcount(g)
  denom <- (n_nodos - 1) * (n_nodos - 2) / 2
  centr$Intermediacion_norm <- if (denom > 0) centr$Intermediacion / denom else 0
  centr$Impacto <- round(w_centr * centr$Intermediacion_norm +
                         w_grado * (centr$Grado / grado_max), 4)
  out[centr$Variable] <- centr$Impacto
  out
}

# --- BOOTSTRAP ---
set.seed(2024)
n_boot <- 1000
n_region <- 1200
umbrales <- c(0.05, 0.10, 0.15)
res <- data.frame()

for (thr in umbrales) {
  cat(sprintf("\nThreshold |r| > %.2f\n", thr))
  ref <- impacto_nodos(cor(pooled[, vars_grafo], use = "pairwise.complete.obs",
                           method = "spearman"), thr, vars_grafo)
  ref_node <- names(ref)[which.max(ref)]
  hit <- logical(n_boot); top3 <- logical(n_boot); rho <- numeric(n_boot)

  for (b in seq_len(n_boot)) {
    idx <- sample.int(nrow(pooled), n_region, replace = TRUE)
    cb <- cor(pooled[idx, vars_grafo], use = "pairwise.complete.obs",
              method = "spearman")
    ib <- impacto_nodos(cb, thr, vars_grafo)
    hit[b]  <- names(ib)[which.max(ib)] == ref_node
    top3[b] <- ref_node %in% names(sort(ib, decreasing = TRUE))[1:3]
    rho[b]  <- suppressWarnings(cor(ib, ref, method = "spearman"))
  }

  p <- mean(hit)
  se <- sqrt(p * (1 - p) / n_boot)
  res <- rbind(res, data.frame(
    Threshold = sprintf("|r| > %.2f", thr),
    Reference_node = ref_node,
    Recovery_pct = round(100 * p, 1),
    CI_low = round(100 * (p - 1.96 * se), 1),
    CI_high = round(100 * (p + 1.96 * se), 1),
    Top3_pct = round(100 * mean(top3), 1),
    Mean_spearman = round(mean(rho), 2)
  ))
  cat(sprintf("  reference node: %s | recovered %.1f%% (95%% CI %.1f-%.1f) | top-3 %.1f%% | mean rho %.2f\n",
              ref_node, 100 * p, 100 * (p - 1.96 * se), 100 * (p + 1.96 * se),
              100 * mean(top3), mean(rho)))
}

cat("\n=== SUMMARY ===\n")
print(res, row.names = FALSE)
write.csv(res, "MPCS_bootstrap_stability.csv", row.names = FALSE)
cat("\nSaved: MPCS_bootstrap_stability.csv\n")
