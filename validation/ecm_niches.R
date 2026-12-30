# ECM niches across the cohort: niche fractions and cell type composition per lung, neighborhood
# enrichment, and sensitivity of the results to normalization, spot filtering, niche threshold,
# neighbor graph and the omission of single lungs (Supplementary Figure 2).
# Run from the repository folder after source("install.R"), with IPF_cohort_MatriSpace.rds and
# the processed single section from the web application export (step 1.10), saved as
# IPF_single_section_processed.rds, in the same folder. Tables are written to validation/tables/ecm_niches.

suppressPackageStartupMessages({library(Seurat); library(matrispace); library(Matrix)})
source("cohort_helpers.R")
stopifnot(packageVersion("matrispace") == "0.3.0")
stopifnot(exists("score_matrisome_pair_coexpression", asNamespace("matrispace")))  # release build

out <- "validation/tables/ecm_niches"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
t0 <- Sys.time()
log_step <- function(...) cat(format(Sys.time() - t0, digits = 3), "|", ..., "\n")

niche_levels <- c("interstitial", "basement", "unassigned")
cats <- c("collagens", "proteoglycans", "ecm_glycoproteins",
          "ecm_regulators", "secreted_factors", "ecm_affiliated_proteins")

# The protocol's niche classification (interstitial ECM vs basement membrane markers).
call_niches <- function(o, threshold = 0, assay = "Spatial", layer = NULL) {
  o <- annotate_ecm_niches(o, niches = c("interstitial", "basement"), assay = assay,
                           layer = layer, not_assigned_threshold = threshold, overwrite = TRUE)
  n <- get_ecm_niches(o)[colnames(o)]
  n[is.na(n)] <- "unassigned"
  factor(n, niche_levels)
}

# Benjamini-Hochberg within one family of tests, reported next to the nominal P values.
add_bh <- function(st) { st$p_bh <- p.adjust(st$p_value, "BH"); st }

# Per-lung niche fractions (sections -> blocks -> lungs) and exact permutation tests.
niche_fractions <- function(md, niche) {
  ind <- sapply(niche_levels, function(k) as.numeric(niche == k))
  lung <- summarise_by_lung(cbind(md[, design_cols], ind), niche_levels)
  list(lung = lung, stats = add_bh(permutation_test(lung, niche_levels)))
}

# ------------------------------------------------------------------ cohort and primary niches
obj <- readRDS("IPF_cohort_MatriSpace.rds")
md <- obj[[]]
obj$niche <- call_niches(obj)
primary <- niche_fractions(md, obj$niche)
save_csv(primary$lung, "niche_fractions_per_lung")
save_csv(primary$stats, "niche_fraction_tests")
sec_frac <- as.data.frame.matrix(prop.table(table(obj$section, obj$niche), 1))
sec_frac$section <- rownames(sec_frac)
save_csv(merge(unique(md[, design_cols]), sec_frac), "niche_fractions_per_section")
log_step("niches called", paste(names(table(obj$niche)), table(obj$niche), collapse = ", "))

# ------------------------------------------------------------------ niche cell-type composition
# Per section: mean cell2location proportion in interstitial ECM spots minus unassigned spots
# (percentage points), for sections with >= 20 spots of each; then blocks and lungs.
props <- grep("^prop_", colnames(md), value = TRUE)
comp <- do.call(rbind, lapply(unique(md$section), function(s) {
  ix <- md$section == s
  a <- ix & obj$niche == "interstitial"; b <- ix & obj$niche == "unassigned"
  if (sum(a) < 20 || sum(b) < 20) return(NULL)
  d <- 100 * (colMeans(md[a, props]) - colMeans(md[b, props]))
  data.frame(md[ix, design_cols][1, ], t(d), n_interstitial = sum(a), n_unassigned = sum(b),
             check.names = FALSE, row.names = NULL)
}))
save_csv(comp, "niche_composition_per_section")
save_csv(summarise_by_lung(comp, props), "niche_composition_per_lung")

# ------------------------------------------------------------------ spatial statistics per section
obj <- build_spatial_graph(obj, method = "radius", radius = 120, coordinate_units = "um",
                           graph_name = "ring1")
pair_names <- c("interstitial~interstitial", "interstitial~basement", "interstitial~unassigned",
                "basement~basement", "basement~unassigned", "unassigned~unassigned")
breaks <- c(0, 120, 240, 360, 480, 600)

nhood <- list(); cooc <- list()
for (s in unique(md$section)) {
  sub <- subset(obj, cells = colnames(obj)[obj$section == s])
  sub$niche <- factor(as.character(sub$niche), niche_levels)
  sub <- build_spatial_graph(sub, method = "radius", radius = 120, coordinate_units = "um",
                             graph_name = "ring1")
  ne <- compute_nhood_enrichment(sub, group_by = "niche", graph = "ring1", n_perm = 199, seed = 1)
  z <- ne$zscore
  vals <- sapply(strsplit(pair_names, "~"), function(p)
    if (all(p %in% rownames(z))) z[p[1], p[2]] else NA_real_)
  nhood[[s]] <- data.frame(md[md$section == s, design_cols][1, ], t(setNames(vals, pair_names)),
                           check.names = FALSE, row.names = NULL)
  co <- compute_cooccurrence(sub, group_by = "niche", distance_breaks = breaks,
                             coordinate_units = "um")
  co$section <- s
  cooc[[s]] <- co
}
nhood <- do.call(rbind, nhood)
save_csv(nhood, "nhood_enrichment_per_section")
# Sections lacking a niche (e.g. no interstitial spots) leave NA; summarise over available sections.
nh_lung <- Reduce(function(a, b) merge(a, b, by = c("lung", "condition"), all = TRUE),
                  lapply(pair_names, function(p) {
                    x <- nhood[!is.na(nhood[[p]]), c(design_cols, p)]
                    summarise_by_lung(x, p)
                  }))
nh_lung <- nh_lung[order(nh_lung$condition != "control", nh_lung$lung), ]
save_csv(nh_lung, "nhood_enrichment_per_lung")
nh_ok <- pair_names[colSums(is.na(nh_lung[, pair_names])) == 0]
save_csv(add_bh(permutation_test(nh_lung, nh_ok)), "nhood_enrichment_tests")
cooc <- do.call(rbind, cooc)
save_csv(cooc, "cooccurrence_per_section")
log_step("neighbourhood enrichment and co-occurrence done")

# ------------------------------------------------------------------ matrisome scores (protocol 2.2)
obj <- score_matrisome(obj, include = list_matrisome_signatures(level = "category")$key,
                       assay = "Spatial")
scores <- t(as.matrix(get_matrisome_scores(obj)))
colnames(scores) <- gsub("-", "_", colnames(scores))
obj <- AddMetaData(obj, as.data.frame(scores))
md <- obj[[]]
log_step("matrisome scored")

# ------------------------------------------------------------------ sensitivity: QC filters
qc_sets <- list(Baseline = rep(TRUE, nrow(md)),
                Moderate = md$nCount_Spatial >= 1000 & md$percent_mt < 15,
                Strict = md$nCount_Spatial >= 2000 & md$percent_mt < 10)
qc_rows <- lapply(names(qc_sets), function(q) {
  keep <- qc_sets[[q]]
  sub <- subset(obj, cells = colnames(obj)[keep])
  n <- call_niches(sub)
  nf <- niche_fractions(sub[[]], n)
  agree <- mean(as.character(n) == as.character(obj$niche[colnames(sub)]))
  sc <- permutation_test(summarise_by_lung(sub, cats), cats)
  data.frame(qc = q, spots = sum(keep), retained_pct = 100 * mean(keep),
             niche_agreement_pct = 100 * agree,
             interstitial_diff_pp = 100 * nf$stats$difference[nf$stats$feature == "interstitial"],
             interstitial_p = nf$stats$p_value[nf$stats$feature == "interstitial"],
             collagen_diff = sc$difference[sc$feature == "collagens"],
             categories_p_0.029 = sum(sc$p_value < 0.03))
})
save_csv(do.call(rbind, qc_rows), "sensitivity_qc")
log_step("QC sensitivity done")

# ------------------------------------------------------------------ sensitivity: niche threshold
thr_rows <- lapply(c(-0.1, 0, 0.1, 0.25), function(th) {
  n <- call_niches(obj, threshold = th)
  nf <- niche_fractions(md, n)
  st <- nf$stats[nf$stats$feature == "interstitial", ]
  data.frame(threshold = th, assigned_pct = 100 * mean(n != "unassigned"),
             interstitial_control_pct = 100 * st$mean_control, interstitial_ipf_pct = 100 * st$mean_ipf,
             interstitial_diff_pp = 100 * st$difference, interstitial_p = st$p_value)
})
save_csv(do.call(rbind, thr_rows), "sensitivity_threshold")
log_step("threshold sensitivity done")

# ------------------------------------------------------------------ sensitivity: neighbour graph
obj <- adjust_for_depth(obj, features = cats)
adj <- paste0(cats, "_adj")
obj <- build_spatial_graph(obj, method = "radius", radius = 240, coordinate_units = "um",
                           graph_name = "r240")
obj <- build_spatial_graph(obj, method = "knn", k = 6, graph_name = "knn6")
graph_rows <- list(); graph_lung <- list()
for (g in c("ring1", "r240", "knn6")) {
  moran <- section_morans_i(obj, features = adj, graph = g, n_perm = 199)
  lung <- summarise_by_lung(moran, features = adj)
  st <- add_bh(permutation_test(lung, adj))
  graph_rows[[g]] <- cbind(graph = g, st)
  graph_lung[[g]] <- cbind(graph = g, lung)
  log_step("Moran's I on", g)
}
save_csv(do.call(rbind, graph_rows), "sensitivity_graph_tests")
save_csv(do.call(rbind, graph_lung), "sensitivity_graph_per_lung")

# ------------------------------------------------------------------ sensitivity: leave one lung out
# The classifier z-scales markers across all spots, so it is refitted without the omitted lung.
lungs <- unique(md$lung)
loo <- do.call(rbind, lapply(lungs, function(l) {
  sub <- subset(obj, cells = colnames(obj)[obj$lung != l])
  n <- call_niches(sub)
  nf <- niche_fractions(sub[[]], n)
  x <- nf$lung; st <- nf$stats[nf$stats$feature == "interstitial", ]
  s <- summarise_by_lung(sub[[]], cats)
  data.frame(omitted = l, interstitial_diff_pp = 100 * st$difference, interstitial_p = st$p_value,
             complete_separation = min(x$interstitial[x$condition == "IPF"]) >
               max(x$interstitial[x$condition == "control"]),
             niche_agreement_pct = 100 * mean(as.character(n) == as.character(obj$niche[colnames(sub)])),
             collagen_diff = mean(s$collagens[s$condition == "IPF"]) -
               mean(s$collagens[s$condition == "control"]))
}))
save_csv(loo, "sensitivity_leave_one_lung_out")
log_step("leave-one-out done")

# ------------------------------------------------------------------ sensitivity: normalisation
if (file.exists("IPF_single_section_processed.rds")) {
  web <- readRDS("IPF_single_section_processed.rds")   # the web app's own SCTransform output (used for the paper)
} else {
  # Fallback: SCTransform on the Zenodo section. Close to, but not identical with, the app's
  # output (the app also updates gene symbols before normalising).
  warning("Web-app section not found; running SCTransform on ", "IPF_single_section.rds")
  web <- SCTransform(readRDS("IPF_single_section.rds"), assay = "Spatial", verbose = FALSE)
}
web <- NormalizeData(web, assay = "Spatial", normalization.method = "LogNormalize",
                     scale.factor = 1e4, verbose = FALSE)
norm_calls <- list(LogNormalize = call_niches(web, assay = "Spatial", layer = "data"),
                   SCTransform = call_niches(web, assay = "SCT", layer = "data"))
kappa <- function(a, b) {
  t <- table(factor(a, niche_levels), factor(b, niche_levels)); n <- sum(t)
  po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2
  (po - pe) / (1 - pe)
}
norm_scores <- lapply(c(Spatial = "Spatial", SCT = "SCT"), function(a) {
  w <- score_matrisome(web, include = list_matrisome_signatures(level = "category")$key,
                       assay = a, layer = "data", overwrite = TRUE)
  t(as.matrix(get_matrisome_scores(w)))
})
rho <- sapply(colnames(norm_scores$Spatial), function(k)
  cor(norm_scores$Spatial[, k], norm_scores$SCT[colnames(web), k], method = "spearman"))
# The archived object's own classification column includes the legacy vascular class, which the
# web app view (Figure 2G) does not show, so it is not used as a comparator here.
norm <- data.frame(comparison = "LogNormalize vs SCTransform",
                   agreement_pct = 100 * mean(norm_calls$LogNormalize == norm_calls$SCTransform),
                   kappa = kappa(norm_calls$LogNormalize, norm_calls$SCTransform))
save_csv(norm, "sensitivity_normalisation_niches")
save_csv(data.frame(category = names(rho), spearman_rho = rho), "sensitivity_normalisation_scores")
save_csv(data.frame(spot = colnames(web), LogNormalize = norm_calls$LogNormalize,
                    SCTransform = norm_calls$SCTransform), "single_section_niche_calls")
log_step("normalisation comparison done")

# ------------------------------------------------------------------ map data and run record
xy <- do.call(rbind, lapply(Images(obj), function(i) GetTissueCoordinates(obj[[i]])))
maps <- data.frame(spot = colnames(obj), md[, c(design_cols)], niche = obj$niche,
                   x = xy$x[match(colnames(obj), xy$cell)], y = xy$y[match(colnames(obj), xy$cell)])
saveRDS(maps, file.path(out, "niche_map_data.rds"))
save_csv(data.frame(step = "total", minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
                    peak_memory_mb = sum(gc()[, 6])), "runtime")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
log_step("finished")
