# Chapter 3 figures v2: every file rendered at Word size (<= 16 cm wide, <= 22 cm tall, base font >= 8 pt, 300 dpi).
# Run from CM_EC/region_fixed_2026Dec after 60_all_celltype_summaries.py, 63_export_dataset_metadata.py,
# 61_chapter3_figures.R (co-expression table) and 62_chapter3_enrichment_string.R 1 (enrichment table).
# Output: chapter3_figures_2026Dec_v2/  (v1 folder untouched)
suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(scales); library(httr); library(igraph); library(ggraph)
})
OUT <- "chapter3_figures_2026Dec_v2"; V1 <- "chapter3_figures_2026Dec"; D1 <- file.path(V1, "data"); D2 <- file.path(OUT, "data"); R <- "results_broad"
dir.create(D2, recursive = TRUE, showWarnings = FALSE)
FIG <- c(donor = "#4DBBD5", DCM = "#E64B35"); REG <- c(LV = "#3C5488", RV = "#F39B7F")
PDE <- c("PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A")
ML <- read.csv("mech_list_2026Dec/mech_main_list_FINAL.csv", stringsAsFactors = FALSE)
CAT_LEV <- c("Sarcomere/Z-disc", "Cytoskeleton", "Intercalated disc/sarcolemma", "Focal adhesion/integrin", "ECM/integrin", "Ion channel", "Nucleus/LINC")
CAT_SHORT <- c("Sarcomere /\nZ-disc", "Cyto-\nskeleton", "Intercalated\ndisc", "Focal\nadhesion", "ECM /\nintegrin", "Ion\nchannel", "Nucleus")
ML$category <- factor(ML$category, CAT_LEV)
MECH <- ML$gene[order(ML$category, ML$gene)]
SIZES <- data.frame()
save2 <- function(p, name, w, h) {   # w, h in cm
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
  SIZES <<- rbind(SIZES, data.frame(file = name, width_cm = w, height_cm = h))
}
TH <- theme_classic(base_size = 9) + theme(plot.title = element_text(size = 10), legend.text = element_text(size = 8), legend.title = element_text(size = 8))
star <- function(f) ifelse(is.na(f), "", ifelse(f < 0.001, "***", ifelse(f < 0.01, "**", ifelse(f < 0.05, "*", ""))))
de <- function(nm, dir = R) { d <- read.csv(file.path(dir, paste0(nm, "_edgeR_all.csv")), stringsAsFactors = FALSE); d[!is.na(d$symbol) & !duplicated(d$symbol), ] }
nlog <- read.csv(file.path(R, "contrast_sample_sizes.csv"), stringsAsFactors = FALSE)
nof <- function(nm) nlog$n[match(nm, nlog$contrast)]
CTLAB <- c(CM = "Cardiomyocytes", EC = "Endothelial cells")
gl <- guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))

# ================= Dataset description (Methods / Intro) =================
u <- read.csv(file.path(D2, "umap_subsample_meta.csv.gz"), stringsAsFactors = FALSE); set.seed(1); u <- u[sample(nrow(u)), ]
DIS <- c(normal = "Non-failing donor", `dilated cardiomyopathy` = "DCM", `arrhythmogenic right ventricular cardiomyopathy` = "ARVC", `non-compaction cardiomyopathy` = "NCCM")
DISCOL <- c(`Non-failing donor` = "#4DBBD5", DCM = "#E64B35", ARVC = "#00A087", NCCM = "#B09C85")
u$dis <- factor(DIS[u$disease], DIS)
TIS <- c(`heart left ventricle` = "LV free wall", `interventricular septum` = "Septum", `apex of heart` = "Apex", `heart right ventricle` = "RV free wall")
u$tis <- factor(TIS[u$tissue], TIS)
th_um <- theme_void(base_size = 9) + theme(plot.title = element_text(size = 10, hjust = 0.5), legend.text = element_text(size = 8))
um <- function(col, title, pal = NULL) {
  p <- ggplot(u, aes(UMAP1, UMAP2, colour = .data[[col]])) + geom_point(size = 0.02, alpha = 0.35, stroke = 0) + coord_equal() + th_um + gl + labs(title = title, colour = NULL)
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal); p }
CTN <- c(`cardiac muscle cell` = "Cardiomyocyte", `endothelial cell` = "Endothelial", `fibroblast of cardiac tissue` = "Fibroblast", `mural cell` = "Mural",
         `myeloid cell` = "Myeloid", lymphocyte = "Lymphocyte", `mast cell` = "Mast", adipocyte = "Adipocyte", `cardiac neuron` = "Neuronal", unknown = "Unassigned")
u$ct <- factor(CTN[u$cell_type], CTN)
save2(um("ct", "Cell type") + scale_colour_manual(values = c(hue_pal()(9), "grey80")), "Fig1a_UMAP_cell_type", 16, 11)
save2(um("dis", "Disease (all donors in the atlas)", DISCOL), "Data1_UMAP_disease", 16, 11)
save2(um("sex", "Sex", c(female = "#E7889B", male = "#5A8DC8")), "Data2_UMAP_sex", 16, 11)
save2(um("Region_x", "Region", REG), "Data3_UMAP_region", 16, 11)
save2(um("tis", "Sampled tissue", c(`LV free wall` = "#3C5488", Septum = "#8491B4", Apex = "#91D1C2", `RV free wall` = "#F39B7F")), "Data4_UMAP_tissue", 16, 11)
gord <- names(sort(table(u$Primary.Genetic.Diagnosis), decreasing = TRUE)); gord <- c("control", setdiff(gord, "control"))
u$geno <- factor(u$Primary.Genetic.Diagnosis, gord)
gpal <- setNames(c("grey75", hue_pal()(length(gord) - 1)), gord)
save2(um("geno", "Primary genetic diagnosis", gpal), "Data5_UMAP_genetic_diagnosis", 16, 11)
dt <- read.csv(file.path(D2, "donor_table.csv"), stringsAsFactors = FALSE); dt$dis <- factor(DIS[dt$disease], DIS)
bt <- TH + theme(legend.position = "right")
p <- ggplot(dt, aes(dis, fill = dis)) + geom_bar(width = 0.7) + geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.3, size = 2.8) +
  scale_fill_manual(values = DISCOL, guide = "none") + scale_y_continuous(expand = expansion(c(0, 0.12))) + bt + labs(x = NULL, y = "Donors", title = "Donors per disease")
save2(p, "Data6_bar_donors_by_disease", 12, 7)
p <- ggplot(dt, aes(dis, fill = sex)) + geom_bar(width = 0.7) + geom_text(stat = "count", aes(label = after_stat(count)), position = position_stack(vjust = 0.5), size = 2.8) +
  scale_fill_manual(values = c(female = "#E7889B", male = "#5A8DC8")) + scale_y_continuous(expand = expansion(c(0, 0.05))) + bt + labs(x = NULL, y = "Donors", fill = NULL, title = "Donors per disease and sex")
save2(p, "Data7_bar_donors_by_sex", 12, 7)
dt$geno <- factor(dt$genotype, rev(names(sort(table(dt$genotype)))))
p <- ggplot(dt, aes(y = geno, fill = dis)) + geom_bar(width = 0.7) + geom_text(stat = "count", mapping = aes(y = geno, label = after_stat(count)), hjust = -0.3, size = 2.8, inherit.aes = FALSE) +
  scale_fill_manual(values = DISCOL) + scale_x_continuous(expand = expansion(c(0, 0.1))) + bt + labs(y = NULL, x = "Donors", fill = NULL, title = "Donors per primary genetic diagnosis")
save2(p, "Data8_bar_donors_by_genetic_diagnosis", 16, 10)
nr <- read.csv(file.path(D2, "nuclei_by_region.csv"), stringsAsFactors = FALSE); nr$tis <- factor(TIS[nr$tissue], TIS); nr$dis <- factor(DIS[nr$disease], DIS)
p <- ggplot(nr, aes(tis, n_nuclei / 1000, fill = dis)) + geom_col(width = 0.7) + scale_fill_manual(values = DISCOL) +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + bt + labs(x = NULL, y = "Nuclei (x1000)", fill = NULL, title = "Nuclei per sampled tissue")
save2(p, "Data9_bar_nuclei_by_region", 16, 8)

# Fig1b/c: pseudobulk samples and nuclei per cell type (Word-size split of v1 Fig1 D/E)
cmm <- read.csv(file.path(R, "CM_region_pseudobulk_meta.csv"), stringsAsFactors = FALSE); ecm <- read.csv(file.path(R, "EC_region_pseudobulk_meta.csv"), stringsAsFactors = FALSE)
ns <- rbind(data.frame(ct = "CM", as.data.frame(table(region = cmm$region, group = cmm$disease2))), data.frame(ct = "EC", as.data.frame(table(region = ecm$region, group = ecm$disease2))))
ns <- ns[ns$group %in% c("donor", "DCM"), ]; ns$group <- factor(ns$group, c("donor", "DCM"))
p <- ggplot(ns, aes(region, Freq, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = Freq), position = position_dodge(0.8), vjust = -0.3, size = 2.8) + facet_wrap(~ ct, labeller = as_labeller(CTLAB)) +
  scale_fill_manual(values = FIG) + TH + theme(strip.background = element_blank(), strip.text = element_text(size = 9)) +
  labs(x = NULL, y = "Pseudobulk samples\n(donors with >= 100 nuclei)", fill = NULL) + scale_y_continuous(expand = expansion(c(0, 0.15)))
save2(p, "Fig1b_pseudobulk_samples", 12, 7)
sc <- read.csv(file.path(D1, "sample_counts.csv"), stringsAsFactors = FALSE); sc <- sc[sc$group != "other" & sc$cell_type != "unknown", ]
nuc <- aggregate(n_nuclei ~ cell_type + group, sc, sum); nuc$group <- factor(nuc$group, c("donor", "DCM")); nuc$ct <- CTN[nuc$cell_type]
nuc$ct <- factor(nuc$ct, names(sort(tapply(nuc$n_nuclei, nuc$ct, sum))))
p <- ggplot(nuc, aes(n_nuclei / 1000, ct, fill = group)) + geom_col() + scale_fill_manual(values = FIG) + TH +
  scale_x_continuous(expand = expansion(c(0, 0.05))) + labs(x = "Nuclei (x1000), donor + DCM", y = NULL, fill = NULL)
save2(p, "Fig1c_nuclei_per_cell_type", 12, 7)

# ================= Fig2 PDE dot plot (all cell types) =================
dd <- read.csv(file.path(D1, "dot_by_sample.csv.gz"), stringsAsFactors = FALSE)
dd <- dd[dd$group %in% c("donor", "DCM") & dd$cell_type != "unknown" & dd$n_nuclei >= 20, ]
dd$pct <- 100 * dd$n_detected / dd$n_nuclei; dd$expr <- dd$sum_lognorm / dd$n_nuclei
ag <- aggregate(cbind(pct, expr) ~ cell_type + group + Region_x + gene, dd, mean)
ag$ct <- factor(CTN[ag$cell_type], CTN[1:9]); ag$group <- factor(ag$group, c("donor", "DCM"), c("Donor", "DCM"))
mm <- function(x) { r <- range(x$expr); x$sc <- if (diff(r) > 0) (x$expr - r[1]) / diff(r) else 0; x }   # per-gene 0-1 (standard scale)
DOTCOL <- scale_colour_gradientn(colours = c("#FFE9A8", "#FDB863", "#E66101", "#B2182B", "#67001F"), limits = c(0, 1), breaks = c(0, 0.5, 1),
                                 name = "Mean expression\n(scaled 0-1\nper gene)")
CAP <- 60
dotsize <- scale_size_continuous(range = c(0.8, 4.2), limits = c(0, CAP), breaks = c(1, 10, 30, 60), labels = c("1", "10", "30", ">=60"), name = "% nuclei\nexpressing")
x2 <- do.call(rbind, lapply(split(ag[ag$gene %in% PDE, ], ag$gene[ag$gene %in% PDE]), mm)); x2$gene <- factor(x2$gene, rev(PDE)); x2$pctc <- pmin(x2$pct, CAP)
F2 <- ggplot(x2, aes(ct, gene)) + geom_point(aes(size = pctc, colour = sc)) + dotsize + DOTCOL + facet_grid(group ~ Region_x) +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7.5), panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
                                   strip.text = element_text(size = 9), plot.title = element_text(size = 10)) +
  labs(title = "PDE family across cardiac cell types", x = NULL, y = NULL)
save2(F2, "Fig2_PDE_family_dotplot", 16, 18)
write.csv(x2, file.path(D2, "Fig2_dotplot_values.csv"), row.names = FALSE)

# ================= Fig3 mech dot plot: CM + EC only, Donor and DCM separate =================
x3 <- ag[ag$gene %in% MECH & ag$cell_type %in% c("cardiac muscle cell", "endothelial cell"), ]
x3 <- do.call(rbind, lapply(split(x3, x3$gene), mm))      # scaled across CM/EC x region x both groups -> Donor and DCM files share one scale
x3$col <- factor(paste(ifelse(x3$cell_type == "cardiac muscle cell", "CM", "EC"), x3$Region_x), c("CM LV", "CM RV", "EC LV", "EC RV"))
x3$category <- factor(CAT_SHORT[match(as.character(ML$category[match(x3$gene, ML$gene)]), CAT_LEV)], CAT_SHORT)
x3$gene <- factor(x3$gene, rev(MECH)); x3$pctc <- pmin(x3$pct, CAP)
write.csv(x3, file.path(D2, "Fig3_dotplot_values.csv"), row.names = FALSE)
for (g in c("Donor", "DCM")) {
  p <- ggplot(x3[x3$group == g, ], aes(col, gene)) + geom_point(aes(size = pctc, colour = sc)) + dotsize + DOTCOL +
    facet_grid(category ~ ., scales = "free_y", space = "free_y") +
    theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"), strip.text.y = element_text(angle = 0, size = 7.5),
                                     axis.text.x = element_text(size = 8.5), plot.title = element_text(size = 10)) +
    labs(title = paste0(g, ": mechanosensitive list (48 genes)"), x = NULL, y = NULL)
  save2(p, paste0("Fig3", ifelse(g == "Donor", "a", "b"), "_mechanosensitive_dotplot_", g), 12, 22)
}

# ================= volcano helper (label rule) =================
volc <- function(d, title, xlab = "log2 fold change (DCM / donor)") {
  d$nl <- -log10(pmax(d$FDR, 1e-300))
  d$st <- ifelse(d$FDR >= 0.05, "Not significant (FDR >= 0.05)", ifelse(d$logFC > 0, ifelse(d$logFC >= 1, "Up: FDR < 0.05, |log2FC| >= 1", "Up: FDR < 0.05, |log2FC| < 1"), ifelse(d$logFC <= -1, "Down: FDR < 0.05, |log2FC| >= 1", "Down: FDR < 0.05, |log2FC| < 1")))
  lab <- d[(d$symbol %in% PDE & d$FDR < 0.05) | (d$symbol %in% MECH & d$FDR < 0.05 & abs(d$logFC) >= 1), ]
  lab$kind <- factor(ifelse(lab$symbol %in% PDE, "PDE", "Mechanosensitive list"), c("PDE", "Mechanosensitive list"))
  nup <- sum(d$FDR < 0.05 & d$logFC > 0); ndn <- sum(d$FDR < 0.05 & d$logFC < 0)
  ggplot(d, aes(logFC, nl)) + geom_point(aes(colour = st), size = 0.4, alpha = 0.6, stroke = 0) +
    scale_colour_manual(values = c(`Up: FDR < 0.05, |log2FC| >= 1` = "#D62728", `Up: FDR < 0.05, |log2FC| < 1` = "#F4A3A3", `Down: FDR < 0.05, |log2FC| >= 1` = "#1F77B4", `Down: FDR < 0.05, |log2FC| < 1` = "#A6CEE3", `Not significant (FDR >= 0.05)` = "grey85"),
                        breaks = c("Up: FDR < 0.05, |log2FC| >= 1", "Up: FDR < 0.05, |log2FC| < 1", "Down: FDR < 0.05, |log2FC| >= 1", "Down: FDR < 0.05, |log2FC| < 1", "Not significant (FDR >= 0.05)"), name = NULL) +
    geom_point(data = lab, aes(fill = kind), shape = 21, size = 1.8, colour = "black") +
    scale_fill_manual(values = c(PDE = "#F2C14E", `Mechanosensitive list` = "#7E6148"), name = NULL, drop = FALSE) +
    geom_text_repel(data = lab, aes(label = symbol, fontface = ifelse(kind == "PDE", "bold", "plain")), size = 2.8, max.overlaps = 50, min.segment.length = 0, seed = 1) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3) + geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.3) +
    TH + theme(legend.position = "right") + gl +
    labs(title = title, subtitle = sprintf("%d up, %d down (FDR < 0.05)", nup, ndn), x = xlab, y = "-log10 FDR")
}
pdebar <- function(ct) {
  b <- do.call(rbind, lapply(c("LV", "RV"), function(rg) { d <- de(paste0(ct, "_", rg, "_DCM_vs_donor"))
    x <- d[match(PDE, d$symbol), c("symbol", "logFC", "FDR")]; x$symbol <- PDE; x$region <- rg; x }))
  b$sig <- !is.na(b$FDR) & b$FDR < 0.05; b$st <- star(b$FDR); b$symbol <- factor(b$symbol, PDE)
  ggplot(b, aes(symbol, logFC, fill = region, alpha = sig)) + geom_col(position = position_dodge(0.8), width = 0.72, colour = "grey30", linewidth = 0.2) +
    geom_text(aes(label = st, y = logFC + ifelse(logFC >= 0, 0.06, -0.22), group = region), position = position_dodge(0.8), size = 2.8, alpha = 1) +
    scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 1), guide = "none") + scale_fill_manual(values = REG) + geom_hline(yintercept = 0, linewidth = 0.3) +
    TH + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = paste0(CTLAB[ct], ": PDE family, DCM vs donor"), subtitle = "Faded = FDR >= 0.05; no bar = not tested", x = NULL, y = "log2 fold change (DCM / donor)", fill = NULL)
}
for (ct in c("CM", "EC")) {
  fn <- ifelse(ct == "CM", "Fig4", "Fig5")
  for (rg in c("LV", "RV")) { nm <- paste0(ct, "_", rg, "_DCM_vs_donor")
    save2(volc(de(nm), paste0(CTLAB[ct], ", ", rg, ": DCM vs donor (", nof(nm), ")")), paste0(fn, ifelse(rg == "LV", "a_", "b_"), ct, "_", rg, "_volcano"), 16, 11) }
  save2(pdebar(ct), paste0(fn, "c_", ct, "_PDE_bar"), 16, 8)
}
# Fig6 paired LV vs RV
k <- 0
for (ct in c("CM", "EC")) for (g in c("donor", "DCM")) { k <- k + 1; nm <- paste0(ct, "_", g, "_LV_vs_RV")
  save2(volc(de(nm), paste0(CTLAB[ct], ", ", g, ": LV vs RV (paired, ", nof(nm), ")"), "log2 fold change (LV / RV)"), paste0("Fig6", letters[k], "_", nm, "_volcano"), 16, 11) }

# ================= Fig7 / Fig8 genotype heatmaps (LV), CM and EC separate =================
GENO <- c("TTN", "RBM20", "LMNA", "PVneg"); CONTR <- c(paste(GENO, "vs donor"), paste(setdiff(GENO, "PVneg"), "vs PVneg"))
geno_df <- function(ct, genes) {
  cols <- c(paste0(GENO, "_vs_donor"), paste0(setdiff(GENO, "PVneg"), "_vs_PVneg"))
  do.call(rbind, lapply(cols, function(cn) {
    f <- file.path(R, paste0(ct, "_LV_", cn, "_edgeR_all.csv")); x <- data.frame(symbol = genes, logFC = NA_real_, FDR = NA_real_)
    if (file.exists(f)) { d <- de(paste0(ct, "_LV_", cn)); i <- match(genes, d$symbol); x$logFC <- d$logFC[i]; x$FDR <- d$FDR[i] }
    x$contrast <- sub("_vs_", " vs ", cn); x$comparator <- ifelse(grepl("donor$", cn), "vs donor", "vs PVneg DCM"); x }))
}
HMF <- scale_fill_gradient2(low = "#3C8DBC", mid = "white", high = "#E64B35", limits = c(-2, 2), oob = squish, na.value = "grey90", name = "log2FC")
for (ct in c("CM", "EC")) {
  x <- geno_df(ct, PDE); x$st <- star(x$FDR); x$symbol <- factor(x$symbol, PDE); x$contrast <- factor(x$contrast, rev(CONTR))
  p <- ggplot(x, aes(symbol, contrast, fill = logFC)) + geom_tile(colour = "white") + geom_text(aes(label = st), size = 2.8, vjust = 0.75) + HMF +
    facet_grid(comparator ~ ., scales = "free_y", space = "free_y") + theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), strip.text.y = element_text(angle = 0, size = 8), plot.title = element_text(size = 10)) +
    labs(title = paste0(CTLAB[ct], " (LV): PDE family by genotype"), subtitle = "Grey = not tested", x = NULL, y = NULL)
  save2(p, paste0("Fig7", ifelse(ct == "CM", "a", "b"), "_", ct, "_PDE_genotype_heatmap_LV"), 16, 8.5)
  x <- geno_df(ct, MECH); x$st <- star(x$FDR); x$symbol <- factor(x$symbol, rev(MECH)); x$contrast <- factor(x$contrast, CONTR)
  x$category <- factor(CAT_SHORT[match(as.character(ML$category[match(x$symbol, ML$gene)]), CAT_LEV)], CAT_SHORT)
  p <- ggplot(x, aes(contrast, symbol, fill = logFC)) + geom_tile(colour = "white") + geom_text(aes(label = st), size = 2.8, vjust = 0.75) + HMF +
    facet_grid(category ~ comparator, scales = "free", space = "free") + theme_minimal(base_size = 8.5) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5), axis.text.y = element_text(size = 8), panel.grid = element_blank(),
          strip.text.y = element_text(angle = 0, size = 7.5), strip.text.x = element_text(size = 8.5), plot.title = element_text(size = 10)) +
    labs(title = paste0(CTLAB[ct], " (LV): mechanosensitive list by genotype"), subtitle = "Grey = not tested", x = NULL, y = NULL)
  save2(p, paste0("Fig8", ifelse(ct == "CM", "a", "b"), "_", ct, "_mechanosensitive_genotype_heatmap_LV"), 14, 22)
}

# ================= Fig9 co-expression (split) =================
coex <- read.csv(file.path(D1, "coexpression_PDE_x_final_mech_adjusted.csv"), stringsAsFactors = FALSE)
cx <- coex[coex$ct == "CM", ]; cx$st <- star(cx$FDR)
cx$category <- factor(CAT_SHORT[match(as.character(ML$category[match(cx$mech, ML$gene)]), CAT_LEV)], CAT_SHORT)
cx$mech <- factor(cx$mech, rev(MECH)); cx$pde <- factor(cx$pde, PDE[PDE %in% cx$pde]); cx$pde4 <- grepl("^PDE4", cx$pde)
p <- ggplot(cx, aes(pde, mech, fill = rho)) + geom_tile(colour = "white") +
  geom_tile(data = cx[cx$pde4, ], colour = "black", linewidth = 0.3, fill = NA) + geom_text(aes(label = st), size = 2.6, vjust = 0.75) +
  scale_fill_gradient2(low = "#3C8DBC", mid = "white", high = "#E64B35", limits = c(-0.8, 0.8), oob = squish, name = "Spearman rho\n(adjusted)") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") + theme_minimal(base_size = 8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), strip.text.y = element_text(angle = 0, size = 7.5), plot.title = element_text(size = 10)) +
  labs(title = "Cardiomyocytes: PDE x mechanosensitive co-expression", subtitle = paste0("n = ", cx$n[1], " pseudobulk samples; PDE4 columns outlined"), x = NULL, y = NULL)
save2(p, "Fig9a_CM_PDE_mech_coexpression_heatmap", 15, 22)
pc <- read.csv("pde4a_flna_2026Dec/CM_per_sample_logCPM.csv", stringsAsFactors = FALSE); pc$disease2 <- factor(pc$disease2, c("donor", "DCM"))
as <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_association.csv", stringsAsFactors = FALSE); asx <- as[as$cell_type == "CM" & as$subset %in% c("donor", "DCM"), ]
lab9 <- sprintf("%s: slope %.2f ± %.2f, p = %s (%d donors, %d samples)", asx$subset, asx$LMM_slope, asx$LMM_SE, formatC(asx$LMM_p, format = "g", digits = 2), asx$LMM_n_donors, asx$LMM_n)
p <- ggplot(pc, aes(PDE4A, FLNA, colour = disease2)) + geom_point(aes(shape = region), size = 1.6, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, formula = y ~ x) + scale_colour_manual(values = FIG) + TH +
  labs(x = "PDE4A log2 CPM", y = "FLNA log2 CPM", colour = NULL, shape = NULL, title = "Cardiomyocyte pseudobulk: PDE4A vs FLNA",
       subtitle = paste(c("Mixed model (donor random intercept; region, sex):", lab9), collapse = "\n")) + theme(plot.subtitle = element_text(size = 8))
save2(p, "Fig9b_CM_PDE4A_FLNA_scatter", 16, 11)
rt <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_ratio_tests.csv", stringsAsFactors = FALSE); rt <- rt[rt$cell_type == "CM", ]
pc$ratio <- pc$PDE4A - pc$FLNA
rlab <- sprintf("%s: delta %.2f, p = %s", rt$region, rt$delta_log2, formatC(rt$lm_p, format = "g", digits = 2))
p <- ggplot(pc, aes(region, ratio, fill = disease2)) + geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.65) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 1), size = 0.8) + scale_fill_manual(values = FIG) + TH +
  labs(x = NULL, y = "log2 (PDE4A / FLNA)", fill = NULL, title = "Cardiomyocytes: PDE4A : FLNA ratio",
       subtitle = paste(c("DCM vs donor (linear model + sex):", rlab), collapse = "\n")) + theme(plot.subtitle = element_text(size = 8))
save2(p, "Fig9c_CM_PDE4A_FLNA_ratio", 12, 10)

# ================= Fig10 enrichment (|log2FC| >= 1) =================
E <- read.csv(file.path(V1, "Table_enrichment_CM_LV_DCM_vs_donor.csv"), stringsAsFactors = FALSE)
pick <- do.call(rbind, lapply(split(E, paste(E$source, E$direction)), function(x) { x <- x[order(x$p.adjust), ]; x[unique(c(head(seq_len(nrow(x)), 5), which(x$highlight))), ] }))
pick <- pick[!duplicated(paste(pick$Description, pick$direction)), ]
pick$label <- ifelse(nchar(pick$Description) > 48, paste0(substr(pick$Description, 1, 45), "..."), pick$Description)
pick$label <- paste0(pick$label, ifelse(pick$direction == "up", " (up)", " (down)"))
pick$direction <- factor(pick$direction, c("up", "down"), c("Up in DCM", "Down in DCM"))
pick$hl <- factor(ifelse(pick$highlight, "ECM / adhesion / cytoskeleton", "Other"), c("ECM / adhesion / cytoskeleton", "Other"))
pick$source <- factor(pick$source, c("GO BP", "GO CC", "GO MF", "KEGG"))
F10 <- ggplot(pick, aes(-log10(p.adjust), reorder(label, -log10(p.adjust)))) + geom_point(aes(size = Count, colour = hl, shape = direction)) +
  scale_shape_manual(values = c(`Up in DCM` = 17, `Down in DCM` = 16), name = NULL) +
  scale_colour_manual(values = c(`ECM / adhesion / cytoskeleton` = "#E64B35", Other = "grey40"), name = NULL) + scale_size(range = c(1.5, 4.5)) +
  facet_grid(source ~ ., scales = "free_y", space = "free_y") + geom_vline(xintercept = -log10(0.05), linetype = 2, linewidth = 0.3) +
  theme_bw(base_size = 8) + theme(strip.text.y = element_text(angle = 0, size = 8), legend.position = "bottom", legend.box = "vertical", plot.title = element_text(size = 10),
                                   axis.text.y = element_text(size = 7.5)) +
  labs(x = "-log10 adjusted p", y = NULL, title = "Cardiomyocytes, LV DCM vs donor: over-representation",
       subtitle = "DE genes: FDR < 0.05 and |log2FC| >= 1 (213 up, 336 down)
Background = all genes tested in edgeR")
save2(F10, "Fig10_enrichment_CM_LV_DCM_vs_donor", 16, 22)
write.csv(pick, file.path(D2, "Fig10_terms_shown.csv"), row.names = FALSE)

# ================= Fig11 STRING =================
ann <- read.csv(file.path(V1, "Table_STRING_input_nodes.csv"), stringsAsFactors = FALSE)
net <- read.csv(file.path(V1, "Table_STRING_edges_score400.csv"), stringsAsFactors = FALSE)
ver <- tryCatch(jsonlite::fromJSON(content(GET("https://version.string-db.org/api/json/version", timeout(30)), "text", encoding = "UTF-8"))$string_version[1], error = function(e) NA)
e <- unique(net[, c("preferredName_A", "preferredName_B", "score")])
g <- graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = unique(c(ann$gene, e$preferredName_A, e$preferredName_B))))
g <- simplify(g, edge.attr.comb = list(score = "max"))
mt <- function(col) ann[[col]][match(V(g)$name, ann$gene)]
V(g)$role <- ifelse(mt("PDE4"), "PDE4", ifelse(mt("both_transcriptomics_and_IPMS"), "Transcriptomics + IP-MS", ifelse(mt("IPMS"), "IP-MS only",
             ifelse(mt("coexpressed_with_PDE4"), "Co-expressed with PDE4 (CM)", "DE in CM LV (DCM vs donor)"))))
V(g)$role[is.na(V(g)$role)] <- "DE in CM LV (DCM vs donor)"; V(g)$deg <- degree(g)
# per-edge evidence class from STRING channel scores
ev <- net; ev$key <- apply(ev[, c("preferredName_A", "preferredName_B")], 1, function(x) paste(sort(x), collapse = "|"))
ev <- aggregate(cbind(escore, dscore, tscore, ascore) ~ key, ev, max)
E(g)$key <- apply(ends(g, E(g)), 1, function(x) paste(sort(x), collapse = "|"))
m <- ev[match(E(g)$key, ev$key), ]
E(g)$evid <- factor(ifelse(m$escore > 0 & m$dscore > 0, "Experiments + curated databases", ifelse(m$escore > 0, "Experiments", ifelse(m$dscore > 0, "Curated databases",
                    "Text mining / co-expression only"))), c("Experiments + curated databases", "Experiments", "Curated databases", "Text mining / co-expression only"))
set.seed(3); lay <- create_layout(g, layout = "fr")
NODEFILL <- scale_fill_manual(values = c(PDE4 = "#F2C14E", `Transcriptomics + IP-MS` = "#E64B35", `IP-MS only` = "#F39B7F",
                               `Co-expressed with PDE4 (CM)` = "#3C5488", `DE in CM LV (DCM vs donor)` = "#8491B4"), name = "Node (evidence source)")
nodes_layer <- list(geom_node_point(aes(fill = role, size = deg), shape = 21, colour = "black"), NODEFILL, scale_size(range = c(1.8, 5.5), guide = "none"),
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 3), order = 1)),
  geom_node_text(aes(label = name, fontface = ifelse(role == "PDE4", "bold", "plain")), repel = TRUE, size = 2.6, seed = 1),
  theme_void(base_size = 8), theme(legend.position = "bottom", legend.box = "vertical", legend.title.position = "top", plot.title = element_text(size = 10), plot.subtitle = element_text(size = 8)))
F11 <- ggraph(lay) + geom_edge_link(aes(width = score, colour = score)) +
  scale_edge_width(range = c(0.2, 1.6), limits = c(0.4, 1), breaks = c(0.4, 0.55, 0.7, 0.9), name = "Edge: STRING combined score (0.4 medium, 0.7 high, 0.9 highest confidence)") +
  scale_edge_colour_gradient(low = "grey80", high = "grey10", limits = c(0.4, 1), breaks = c(0.4, 0.55, 0.7, 0.9), guide = "legend", name = "Edge: STRING combined score (0.4 medium, 0.7 high, 0.9 highest confidence)") +
  nodes_layer + labs(title = "Hypothesis network: PDE4 and candidate mechanosensitive partners",
       subtitle = paste0("STRING v", ver, ", Homo sapiens; all associations with combined score >= 0.4"))
save2(F11, "Fig11a_STRING_network_by_score", 16, 18)
F11b <- ggraph(lay) + geom_edge_link(aes(colour = evid), width = 0.6, alpha = 0.85) +
  scale_edge_colour_manual(values = c(`Experiments + curated databases` = "#C2185B", Experiments = "#F06292", `Curated databases` = "#00ACC1", `Text mining / co-expression only` = "grey75"),
                           name = "Edge: evidence behind the association", drop = FALSE, guide = guide_legend(ncol = 2, order = 2)) +
  nodes_layer + labs(title = "Same network, edges coloured by STRING evidence channel",
       subtitle = paste0("STRING v", ver, "; edges with combined score >= 0.4; 'Experiments' = experimentally determined interaction score > 0"))
save2(F11b, "Fig11b_STRING_network_by_evidence", 16, 18)
write.csv(data.frame(edge = E(g)$key, score = E(g)$score, evidence = E(g)$evid), file.path(D2, "Fig11_edge_evidence.csv"), row.names = FALSE)
writeLines(as.character(ver), file.path(D2, "STRING_version.txt"))
write.csv(SIZES, file.path(D2, "figure_sizes_cm.csv"), row.names = FALSE)
print(table(E(g)$evid))
message("done; STRING version ", ver)
