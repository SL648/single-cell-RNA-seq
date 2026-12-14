# Screening-level co-expression: every PDE family gene x every mechanosensitive gene,
# across donor x region pseudobulk samples (region-split; LV = broad by default).
#
# Run from CM_EC/region_fixed_2026Dec:   Rscript 30_coexpression_pseudobulk.R [broad|freewall]
# Output: coexpression_<lv_def>/
#
# Three correlation sets per cell type (Spearman on logCPM):
#   adjusted : all donor + DCM samples, logCPM residualised on disease2 + region + sex
#              (removes "both genes change with DCM" or "both differ LV vs RV")  <- main
#   donor    : donor samples only (LV and RV), residualised on region + sex
#   DCM      : DCM samples only (LV and RV), residualised on region + sex
# Repeated samples from the same donor (LV + RV) are kept; correlations are a screen,
# not an inference, and BH-FDR is computed over the 15 x 50 grid per set.

args <- commandArgs(trailingOnly = TRUE)
LV_DEF <- if (length(args) >= 1) args[1] else "broad"
PB_DIR <- "pseudobulk_by_tissue"
MECH_XLSX <- file.path("..", "Mechanosensitive_Protein_list_updated.xlsx")
OUT <- paste0("coexpression_", LV_DEF)
dir.create(OUT, showWarnings = FALSE)
source("00_utils_edger.R"); source("00_gene_lists.R"); source("10_region_utils.R")

resid_spearman <- function(lc, meta, covs, pde, mech) {
  X <- model.matrix(as.formula(paste("~", paste(covs, collapse = "+"))), data = meta)
  R <- t(apply(lc, 1, function(v) lm.fit(X, v)$residuals))
  out <- expand.grid(pde = pde, mech = mech, stringsAsFactors = FALSE)
  ct <- t(sapply(seq_len(nrow(out)), function(i) {
    a <- R[out$pde[i], ]; b <- R[out$mech[i], ]
    t <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE))
    c(rho = unname(t$estimate), p = t$p.value)
  }))
  out$rho <- ct[, "rho"]; out$p <- ct[, "p"]; out$FDR <- p.adjust(out$p, "BH")
  out$n <- ncol(lc)
  out
}

all_out <- list()
for (ct in CELLTYPES) {
  pb <- collapse_region(read_tissue_pb(ct, PB_DIR), LV_DEF, 100)
  keep <- pb$meta$disease2 %in% c("donor", "DCM")
  pb <- subset_pb(pb, keep)
  y <- DGEList(as.matrix(pb$counts)); y <- calcNormFactors(y)
  lc <- cpm(y, log = TRUE, prior.count = 1)
  sym <- add_symbol_from_ensembl(data.frame(ensembl = rownames(lc)))$symbol
  ok <- !is.na(sym) & !duplicated(sym)
  lc <- lc[ok, ]; rownames(lc) <- sym[ok]; cp <- cpm(y)[ok, ]; rownames(cp) <- sym[ok]
  # expressed = mean CPM >= 1 across samples (screen only genes measurably present)
  expr <- rownames(cp)[rowMeans(cp) >= 1]
  pde <- intersect(PDE_GENES, expr); mech <- intersect(MECH_GENES, expr)
  message(ct, ": ", length(pde), " PDE and ", length(mech), " mech genes with mean CPM >= 1")
  m <- pb$meta; m$disease2 <- factor(m$disease2); m$region <- factor(m$region); m$sex <- factor(m$sex)
  sets <- list(
    adjusted = list(idx = rep(TRUE, nrow(m)), covs = c("disease2", "region", "sex")),
    donor = list(idx = m$disease2 == "donor", covs = c("region", "sex")),
    DCM = list(idx = m$disease2 == "DCM", covs = c("region", "sex")))
  for (s in names(sets)) {
    i <- sets[[s]]$idx
    r <- resid_spearman(lc[, i, drop = FALSE], droplevels(m[i, ]), sets[[s]]$covs, pde, mech)
    r$cell_type <- ct; r$set <- s; r$mech_type <- MECH_TYPE_MAP[r$mech]
    all_out[[paste(ct, s)]] <- r
  }
  # mean expression table (helps read the screen: is the partner actually expressed?)
  ab <- data.frame(cell_type = ct, symbol = c(pde, mech), class = c(rep("PDE", length(pde)), rep("mech", length(mech))),
                   mean_CPM = rowMeans(cp[c(pde, mech), ]), stringsAsFactors = FALSE)
  all_out[[paste(ct, "abundance")]] <- NULL
  write.csv(ab, file.path(OUT, paste0(ct, "_gene_mean_CPM.csv")), row.names = FALSE)
}
res <- do.call(rbind, all_out)
res <- res[order(res$cell_type, res$set, res$p), c("cell_type", "set", "pde", "mech", "mech_type", "rho", "p", "FDR", "n")]
write.csv(res, file.path(OUT, "PDE_x_mech_spearman_all.csv"), row.names = FALSE)

# robust hits: FDR<0.05 in adjusted set and same sign in BOTH donor and DCM subsets
w <- reshape(res[, c("cell_type", "set", "pde", "mech", "mech_type", "rho", "FDR")], idvar = c("cell_type", "pde", "mech", "mech_type"),
             timevar = "set", direction = "wide")
w$robust <- w$FDR.adjusted < 0.05 & sign(w$rho.donor) == sign(w$rho.adjusted) & sign(w$rho.DCM) == sign(w$rho.adjusted)
w <- w[order(w$cell_type, w$FDR.adjusted), ]
write.csv(w, file.path(OUT, "PDE_x_mech_summary_wide.csv"), row.names = FALSE)
write.csv(w[w$pde %in% c("PDE4A", "PDE4B", "PDE4D"), ], file.path(OUT, "PDE4_x_mech_summary.csv"), row.names = FALSE)

# heatmaps: adjusted rho, star = FDR
for (ct in CELLTYPES) {
  d <- res[res$cell_type == ct & res$set == "adjusted", ]
  d$mech <- factor(d$mech, levels = rev(MECH_GENES_ORDERED[MECH_GENES_ORDERED %in% d$mech]))
  d$pde <- factor(d$pde, levels = PDE_GENES[PDE_GENES %in% d$pde])
  d$star <- p_to_star(d$FDR)
  p <- ggplot(d, aes(pde, mech, fill = rho)) + geom_tile(color = "white") +
    geom_text(aes(label = star), size = 2.6) +
    scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35", limits = c(-1, 1)) +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()) +
    labs(title = paste0(ifelse(ct == "CM", "Cardiomyocytes", "Endothelial cells"),
                        ": PDE x mechanosensitive co-expression"),
         subtitle = "Spearman rho across donor x region pseudobulk, adjusted for disease, region, sex; * BH-FDR",
         x = NULL, y = NULL, fill = "rho")
  save_plot_png(file.path(OUT, paste0(ct, "_PDE_x_mech_coexpression_heatmap.png")), p, 6.5, 9)
}
message("Done: ", OUT)
