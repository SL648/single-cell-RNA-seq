# Chapter 3 main figures (screening narrative), region-split pseudobulk, LV = broad (Region_x LV).
# Run from CM_EC/region_fixed_2026Dec after 60_all_celltype_summaries.py.
# Output: chapter3_figures_2026Dec/  (PNG 300 dpi + PDF)
suppressPackageStartupMessages({
  library(Matrix); library(edgeR); library(ggplot2); library(ggrepel); library(patchwork); library(scales)
})
source("00_utils_edger.R"); source("10_region_utils.R")
OUT <- "chapter3_figures_2026Dec"; D <- file.path(OUT, "data"); R <- "results_broad"
dir.create(OUT, showWarnings = FALSE)
FIG <- c(donor = "#4DBBD5", DCM = "#E64B35")
PDE <- c("PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A")
ML <- read.csv("mech_list_2026Dec/mech_main_list_FINAL.csv", stringsAsFactors = FALSE)
CAT_LEV <- c("Sarcomere/Z-disc", "Cytoskeleton", "Intercalated disc/sarcolemma", "Focal adhesion/integrin", "ECM/integrin", "Ion channel", "Nucleus/LINC")
ML$category <- factor(ML$category, CAT_LEV)
MECH <- ML$gene[order(ML$category, ML$gene)]
save2 <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
}
star <- function(f) ifelse(is.na(f), "", ifelse(f < 0.001, "***", ifelse(f < 0.01, "**", ifelse(f < 0.05, "*", ""))))
de <- function(nm) { d <- read.csv(file.path(R, paste0(nm, "_edgeR_all.csv")), stringsAsFactors = FALSE); d[!is.na(d$symbol) & !duplicated(d$symbol), ] }
nlog <- read.csv(file.path(R, "contrast_sample_sizes.csv"), stringsAsFactors = FALSE)
nof <- function(nm) nlog$n[match(nm, nlog$contrast)]
CTLAB <- c(CM = "Cardiomyocytes", EC = "Endothelial cells")

# ================= F1 dataset overview =================
u <- read.csv(file.path(D, "umap_subsample.csv.gz"), stringsAsFactors = FALSE)
u <- u[sample(nrow(u)), ]
th_um <- theme_void(base_size = 10) + theme(legend.key.size = unit(0.35, "cm"), plot.title = element_text(hjust = 0.5))
ga <- guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
p1a <- ggplot(u, aes(UMAP1, UMAP2, colour = cell_type)) + geom_point(size = 0.05, alpha = 0.4) + th_um + ga + labs(title = "Cell type", colour = NULL)
p1b <- ggplot(u, aes(UMAP1, UMAP2, colour = Region_x)) + geom_point(size = 0.05, alpha = 0.4) + th_um + ga +
  scale_colour_manual(values = c(LV = "#3C5488", RV = "#F39B7F")) + labs(title = "Region (LV = free wall, septum, apex)", colour = NULL)
u$group2 <- factor(u$group, c("donor", "DCM", "other"), c("Donor", "DCM", "ARVC / NCCM"))
p1c <- ggplot(u, aes(UMAP1, UMAP2, colour = group2)) + geom_point(size = 0.05, alpha = 0.4) + th_um + ga +
  scale_colour_manual(values = c(Donor = "#4DBBD5", DCM = "#E64B35", `ARVC / NCCM` = "grey75")) + labs(title = "Condition", colour = NULL)
sc <- read.csv(file.path(D, "sample_counts.csv"), stringsAsFactors = FALSE)
sc <- sc[sc$group != "other", ]
cmm <- read.csv(file.path(R, "CM_region_pseudobulk_meta.csv"), stringsAsFactors = FALSE)
ecm <- read.csv(file.path(R, "EC_region_pseudobulk_meta.csv"), stringsAsFactors = FALSE)
ns <- rbind(data.frame(ct = "CM", as.data.frame(table(region = cmm$region, group = cmm$disease2))),
            data.frame(ct = "EC", as.data.frame(table(region = ecm$region, group = ecm$disease2))))
ns$group <- factor(ns$group, c("donor", "DCM"))
p1d <- ggplot(ns, aes(region, Freq, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = Freq), position = position_dodge(0.8), vjust = -0.3, size = 3) +
  facet_wrap(~ ct, labeller = as_labeller(CTLAB)) + scale_fill_manual(values = FIG) + theme_classic(base_size = 10) +
  labs(x = NULL, y = "Pseudobulk samples\n(donors, >= 100 nuclei)", fill = NULL) + scale_y_continuous(expand = expansion(c(0, 0.15)))
nuc <- aggregate(n_nuclei ~ cell_type + group, sc, sum); nuc$group <- factor(nuc$group, c("donor", "DCM"))
nuc$cell_type <- factor(nuc$cell_type, names(sort(tapply(nuc$n_nuclei, nuc$cell_type, sum))))
p1e <- ggplot(nuc, aes(n_nuclei / 1000, cell_type, fill = group)) + geom_col(position = "stack") + scale_fill_manual(values = FIG) +
  theme_classic(base_size = 10) + labs(x = "Nuclei (x1000), donor + DCM", y = NULL, fill = NULL)
F1 <- (p1a | p1b | p1c) / (p1e | p1d) + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "A")
save2(F1, "Fig1_dataset_overview", 15, 9)

# ================= F2 / F3 dot plots across cell types =================
dd <- read.csv(file.path(D, "dot_by_sample.csv.gz"), stringsAsFactors = FALSE)
dd <- dd[dd$group %in% c("donor", "DCM") & dd$cell_type != "unknown" & dd$n_nuclei >= 20, ]
dd$pct <- 100 * dd$n_detected / dd$n_nuclei; dd$expr <- dd$sum_lognorm / dd$n_nuclei
ag <- aggregate(cbind(pct, expr) ~ cell_type + group + Region_x + gene, dd, mean)
ag$cond <- factor(paste(ag$group, ag$Region_x), c("donor LV", "donor RV", "DCM LV", "DCM RV"))
ag <- do.call(rbind, lapply(split(ag, ag$gene), function(x) { s <- sd(x$expr); x$z <- if (s > 0) (x$expr - mean(x$expr)) / s else 0; x }))
ag$z <- pmax(pmin(ag$z, 2.5), -2.5)
ctord <- c("cardiac muscle cell", "endothelial cell", "fibroblast of cardiac tissue", "mural cell", "myeloid cell", "lymphocyte", "mast cell", "adipocyte", "cardiac neuron")
ag$cell_type <- factor(ag$cell_type, ctord, c("Cardiomyocyte", "Endothelial", "Fibroblast", "Mural", "Myeloid", "Lymphocyte", "Mast", "Adipocyte", "Neuronal"))
write.csv(ag, file.path(D, "dotplot_all_celltypes_summary.csv"), row.names = FALSE)
CAP <- 60
dotp <- function(x, title) {
  x$pctc <- pmin(x$pct, CAP)
  ggplot(x, aes(cell_type, gene)) + geom_point(aes(size = pctc, colour = z)) +
    scale_size_continuous(range = c(1.2, 6.5), limits = c(0, CAP), breaks = c(1, 10, 30, 60), labels = c("1", "10", "30", ">=60"), name = "% nuclei\nexpressing") +
    scale_colour_gradient2(low = "#3C5488", mid = "grey88", high = "#E64B35", midpoint = 0, limits = c(-2.5, 2.5), name = "Scaled mean\nexpression") +
    theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 50, hjust = 1), panel.grid.minor = element_blank(),
                                    strip.background = element_rect(fill = "grey95")) +
    labs(title = title, x = NULL, y = NULL)
}
x2 <- ag[ag$gene %in% PDE, ]; x2$gene <- factor(x2$gene, rev(PDE))
F2 <- dotp(x2, "PDE family across cardiac cell types") + facet_grid(. ~ cond)
save2(F2, "Fig2_PDE_family_dotplot", 14, 5.2)
x3 <- ag[ag$gene %in% MECH, ]; x3$category <- ML$category[match(x3$gene, ML$gene)]; x3$gene <- factor(x3$gene, rev(MECH))
F3 <- dotp(x3, "Mechanosensitive candidate list (44 genes) across cardiac cell types") +
  facet_grid(category ~ cond, scales = "free_y", space = "free_y") + theme(strip.text.y = element_text(angle = 0, size = 7))
save2(F3, "Fig3_mechanosensitive_dotplot", 15, 12)

# ================= F4 / F5 DCM vs donor volcano + PDE bars =================
volc <- function(d, title, lab_genes) {
  d$nl <- -log10(pmax(d$FDR, 1e-300)); d$st <- "NS"
  d$st[d$FDR < 0.05 & d$logFC > 1] <- "Up"; d$st[d$FDR < 0.05 & d$logFC < -1] <- "Down"
  d$st[d$FDR < 0.05 & abs(d$logFC) <= 1] <- "FDR<0.05, |logFC|<=1"
  d$kind <- ifelse(d$symbol %in% PDE, "PDE", ifelse(d$symbol %in% MECH, "mech", "other"))
  lab <- d[d$symbol %in% lab_genes & d$FDR < 0.05, ]
  nup <- sum(d$FDR < 0.05 & d$logFC > 0); ndn <- sum(d$FDR < 0.05 & d$logFC < 0)
  ggplot(d, aes(logFC, nl)) + geom_point(aes(colour = st), size = 0.5, alpha = 0.6) +
    scale_colour_manual(values = c(Up = "#E64B35", Down = "#4DBBD5", `FDR<0.05, |logFC|<=1` = "grey55", NS = "grey85"), name = NULL) +
    geom_point(data = lab, aes(fill = kind), shape = 21, size = 1.8, colour = "black") +
    scale_fill_manual(values = c(PDE = "#F2C14E", mech = "#7E6148"), name = NULL, labels = c(PDE = "PDE (FDR<0.05)", mech = "Mechanosensitive list (FDR<0.05)")) +
    geom_text_repel(data = lab, aes(label = symbol, fontface = ifelse(kind == "PDE", "bold", "plain")), size = 2.6, max.overlaps = 40, min.segment.length = 0) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3) + geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.3) +
    theme_classic(base_size = 9) + theme(legend.position = "bottom", legend.box = "vertical") +
    labs(title = title, subtitle = sprintf("%d up, %d down (FDR < 0.05)", nup, ndn), x = "log2 fold change (DCM / donor)", y = "-log10 FDR")
}
pdebar <- function(ct) {
  b <- do.call(rbind, lapply(c("LV", "RV"), function(rg) { d <- de(paste0(ct, "_", rg, "_DCM_vs_donor"))
    x <- d[match(PDE, d$symbol), c("symbol", "logFC", "FDR")]; x$symbol <- PDE; x$region <- rg; x }))
  b$sig <- !is.na(b$FDR) & b$FDR < 0.05; b$st <- star(b$FDR)
  b$symbol <- factor(b$symbol, PDE)
  ggplot(b, aes(symbol, logFC, fill = region, alpha = sig)) + geom_col(position = position_dodge(0.8), width = 0.72, colour = "grey30", linewidth = 0.2) +
    geom_text(aes(label = st, y = logFC + ifelse(logFC >= 0, 0.08, -0.2), group = region), position = position_dodge(0.8), size = 3, alpha = 1) +
    scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 1), guide = "none") +
    scale_fill_manual(values = c(LV = "#3C5488", RV = "#F39B7F")) + geom_hline(yintercept = 0, linewidth = 0.3) +
    theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "PDE family, DCM vs donor (faded = FDR >= 0.05; blank bar = not tested)", x = NULL, y = "log2 fold change (DCM / donor)", fill = NULL)
}
for (ct in c("CM", "EC")) {
  pl <- lapply(c("LV", "RV"), function(rg) { nm <- paste0(ct, "_", rg, "_DCM_vs_donor")
    volc(de(nm), paste0(CTLAB[ct], ": ", rg, " DCM vs donor (", nof(nm), ")"), c(PDE, MECH)) })
  F <- (pl[[1]] | pl[[2]]) / pdebar(ct) + plot_layout(heights = c(1.5, 1), guides = "collect") + plot_annotation(tag_levels = "A")
  save2(F, ifelse(ct == "CM", "Fig4_CM_DCM_vs_donor", "Fig5_EC_DCM_vs_donor"), 12, 10)
}

# ================= F6 paired LV vs RV =================
pl <- list()
for (ct in c("CM", "EC")) for (g in c("donor", "DCM")) {
  nm <- paste0(ct, "_", g, "_LV_vs_RV")
  pl[[nm]] <- volc(de(nm), paste0(CTLAB[ct], ": ", g, " LV vs RV (paired, ", nof(nm), ")"), c(PDE, MECH)) + labs(x = "log2 fold change (LV / RV)")
}
F6 <- wrap_plots(pl, ncol = 2) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A")
save2(F6, "Fig6_paired_LV_vs_RV", 11, 11)

# ================= F7 / F8 genotype heatmaps =================
GENO <- c("TTN", "RBM20", "LMNA", "PVneg")
geno_df <- function(ct, rg, genes) {
  cols <- c(paste0(GENO, "_vs_donor"), paste0(setdiff(GENO, "PVneg"), "_vs_PVneg"))
  do.call(rbind, lapply(cols, function(cn) {
    f <- file.path(R, paste0(ct, "_", rg, "_", cn, "_edgeR_all.csv"))
    x <- data.frame(symbol = genes, logFC = NA_real_, FDR = NA_real_)
    if (file.exists(f)) { d <- de(paste0(ct, "_", rg, "_", cn)); i <- match(genes, d$symbol); x$logFC <- d$logFC[i]; x$FDR <- d$FDR[i] }
    x$contrast <- sub("_vs_", " vs ", cn); x$comparator <- ifelse(grepl("donor$", cn), "vs donor", "vs PVneg DCM"); x$ct <- CTLAB[ct]; x
  }))
}
hm <- function(x, title, lim = 2) {
  x$st <- star(x$FDR); x$lfc <- pmax(pmin(x$logFC, lim), -lim)
  x$contrast <- factor(x$contrast, c(paste(GENO, "vs donor"), paste(setdiff(GENO, "PVneg"), "vs PVneg")))
  ggplot(x, aes(contrast, symbol, fill = lfc)) + geom_tile(colour = "white") + geom_text(aes(label = st), size = 2.6) +
    scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35", limits = c(-lim, lim), na.value = "grey92", name = "log2FC") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
                                         strip.background = element_rect(fill = "grey95", colour = NA)) +
    labs(title = title, x = NULL, y = NULL)
}
x7 <- rbind(geno_df("CM", "LV", PDE), geno_df("EC", "LV", PDE)); x7$symbol <- factor(x7$symbol, rev(PDE))
F7 <- hm(x7, "PDE family by genotype, LV (grey = not tested)") + facet_grid(ct ~ comparator, scales = "free_x", space = "free_x")
save2(F7, "Fig7_PDE_genotype_heatmap_LV", 7.5, 8.5)
x8 <- rbind(geno_df("CM", "LV", MECH), geno_df("EC", "LV", MECH)); x8$category <- ML$category[match(x8$symbol, ML$gene)]
x8$symbol <- factor(x8$symbol, rev(MECH))
F8 <- hm(x8, "Mechanosensitive candidate list by genotype, LV (grey = not tested)") +
  facet_grid(category ~ ct + comparator, scales = "free", space = "free") + theme(strip.text.y = element_text(angle = 0, size = 7))
save2(F8, "Fig8_mechanosensitive_genotype_heatmap_LV", 12, 12)
# supplementary RV genotype heatmaps
x7r <- rbind(geno_df("CM", "RV", PDE), geno_df("EC", "RV", PDE)); x7r$symbol <- factor(x7r$symbol, rev(PDE))
save2(hm(x7r, "PDE family by genotype, RV (supplementary)") + facet_grid(ct ~ comparator, scales = "free_x", space = "free_x"),
      "Supp_PDE_genotype_heatmap_RV", 7.5, 8.5)
x8r <- rbind(geno_df("CM", "RV", MECH), geno_df("EC", "RV", MECH)); x8r$category <- ML$category[match(x8r$symbol, ML$gene)]; x8r$symbol <- factor(x8r$symbol, rev(MECH))
save2(hm(x8r, "Mechanosensitive list by genotype, RV (supplementary)") + facet_grid(category ~ ct + comparator, scales = "free", space = "free") +
        theme(strip.text.y = element_text(angle = 0, size = 7)), "Supp_mechanosensitive_genotype_heatmap_RV", 12, 12)

# ================= F9 co-expression screen =================
pbs <- lapply(c(CM = "CM", EC = "EC"), function(ct) {
  pb <- collapse_region(read_tissue_pb(ct, "pseudobulk_by_tissue"), "broad", 100)
  subset_pb(pb, pb$meta$disease2 %in% c("donor", "DCM")) })
coex <- do.call(rbind, lapply(names(pbs), function(ct) {
  pb <- pbs[[ct]]; y <- calcNormFactors(DGEList(as.matrix(pb$counts)))
  cp <- cpm(y); lc <- cpm(y, log = TRUE, prior.count = 1)
  gt <- read.delim(file.path("pseudobulk_by_tissue", paste0(ct, "_tissue.genes.tsv")), header = FALSE, stringsAsFactors = FALSE)
  s <- gt$V2[match(rownames(lc), gt$V1)]; ok <- !duplicated(s); lc <- lc[ok, ]; cp <- cp[ok, ]; rownames(lc) <- rownames(cp) <- s[ok]
  ex <- rownames(cp)[rowMeans(cp) >= 1]; p <- intersect(PDE, ex); m <- intersect(MECH, ex)
  me <- pb$meta; me$disease2 <- factor(me$disease2); me$region <- factor(me$region); me$sex <- factor(me$sex)
  X <- model.matrix(~ disease2 + region + sex, me)
  Rz <- t(apply(lc[c(p, m), ], 1, function(v) lm.fit(X, v)$residuals))
  g <- expand.grid(pde = p, mech = m, stringsAsFactors = FALSE)
  rr <- t(mapply(function(a, b) { t <- suppressWarnings(cor.test(Rz[a, ], Rz[b, ], method = "spearman", exact = FALSE)); c(t$estimate, t$p.value) }, g$pde, g$mech))
  g$rho <- rr[, 1]; g$p <- rr[, 2]; g$FDR <- p.adjust(g$p, "BH"); g$ct <- ct; g$n <- ncol(lc); g }))
write.csv(coex, file.path(OUT, "data", "coexpression_PDE_x_final_mech_adjusted.csv"), row.names = FALSE)
cx <- coex[coex$ct == "CM", ]; cx$st <- star(cx$FDR)
cx$category <- ML$category[match(cx$mech, ML$gene)]; cx$mech <- factor(cx$mech, rev(MECH)); cx$pde <- factor(cx$pde, PDE[PDE %in% cx$pde])
cx$pde4 <- grepl("^PDE4", cx$pde)
p9a <- ggplot(cx, aes(pde, mech, fill = rho)) + geom_tile(colour = "white") +
  geom_tile(data = cx[cx$pde4, ], colour = "black", linewidth = 0.25, fill = NA) + geom_text(aes(label = st), size = 2.3) +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35", limits = c(-0.8, 0.8), oob = squish, name = "Spearman rho\n(adjusted)") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") + theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), strip.text.y = element_text(angle = 0, size = 6.5)) +
  labs(title = "Cardiomyocytes: PDE x mechanosensitive co-expression", x = NULL, y = NULL)
pc <- read.csv("pde4a_flna_2026Dec/CM_per_sample_logCPM.csv", stringsAsFactors = FALSE)
pc$disease2 <- factor(pc$disease2, c("donor", "DCM"))
as <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_association.csv", stringsAsFactors = FALSE)
asx <- as[as$cell_type == "CM" & as$subset %in% c("donor", "DCM"), ]
lab9 <- sprintf("%s: slope %.2f +/- %.2f, p = %s (%d donors, %d samples)", asx$subset, asx$LMM_slope, asx$LMM_SE,
                formatC(asx$LMM_p, format = "g", digits = 2), asx$LMM_n_donors, asx$LMM_n)
p9b <- ggplot(pc, aes(PDE4A, FLNA, colour = disease2)) + geom_point(aes(shape = region), size = 1.6, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, formula = y ~ x) + scale_colour_manual(values = FIG) +
  theme_classic(base_size = 9) + labs(x = "PDE4A log2 CPM", y = "FLNA log2 CPM", colour = NULL, shape = NULL,
                                      title = "CM pseudobulk: PDE4A vs FLNA", subtitle = paste(c("Mixed model (donor random effect, region, sex):", lab9), collapse = "\n")) +
  theme(plot.subtitle = element_text(size = 7))
rt <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_ratio_tests.csv", stringsAsFactors = FALSE)
pc$ratio <- pc$PDE4A - pc$FLNA
rlab <- sprintf("%s: delta %.2f, p = %s", rt$region[rt$cell_type == "CM"], rt$delta_log2[rt$cell_type == "CM"], formatC(rt$lm_p[rt$cell_type == "CM"], format = "g", digits = 2))
p9c <- ggplot(pc, aes(region, ratio, fill = disease2)) + geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.65) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.8) + scale_fill_manual(values = FIG) +
  theme_classic(base_size = 9) + labs(x = NULL, y = "log2 (PDE4A / FLNA)", fill = NULL, title = "CM PDE4A : FLNA ratio",
                                      subtitle = paste(c("DCM vs donor (lm + sex):", rlab), collapse = "\n")) + theme(plot.subtitle = element_text(size = 7))
F9 <- p9a | (p9b / p9c) ; F9 <- F9 + plot_layout(widths = c(1.15, 1)) + plot_annotation(tag_levels = "A")
save2(F9, "Fig9_coexpression_screen", 13, 11)

# ================= Supplementary: freewall F4 =================
for (ct in c("CM", "EC")) {
  f <- file.path("results_freewall", paste0(ct, "_LV_DCM_vs_donor_edgeR_all.csv"))
  d <- read.csv(f, stringsAsFactors = FALSE); d <- d[!is.na(d$symbol) & !duplicated(d$symbol), ]
  save2(volc(d, paste0(CTLAB[ct], ": LV free wall only, DCM vs donor (supplementary)"), c(PDE, MECH)), paste0("Supp_", ct, "_LVfreewall_DCM_vs_donor_volcano"), 6.5, 6)
}
file.copy("mech_list_2026Dec/mech_candidates_full.csv", file.path(OUT, "Supp_table_mechanosensitive_candidates_794.csv"), overwrite = TRUE)
file.copy("mech_list_2026Dec/mech_main_list_FINAL.csv", file.path(OUT, "Table_mechanosensitive_main_list_44.csv"), overwrite = TRUE)
message("F1-F9 done")
