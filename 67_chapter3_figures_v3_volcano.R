# Chapter 3 figures v3: volcano and PDE bar figures redrawn for a 14.6 cm Word text width, two panels per row.
# Same inputs, colours, thresholds and labelling rule as 64_chapter3_figures_v2.R. Output: chapter3_figures_2026Dec_v3/ (v2 untouched).
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(gridExtra); library(grid) })
OUT <- "chapter3_figures_2026Dec_v3"; R <- "results_broad"
dir.create(OUT, showWarnings = FALSE)
REG <- c(LV = "#3C5488", RV = "#F39B7F")
PDE <- c("PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A")
ML <- read.csv("mech_list_2026Dec/mech_main_list_FINAL.csv", stringsAsFactors = FALSE); MECH <- ML$gene
SIZES <- data.frame()
save2 <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
  SIZES <<- rbind(SIZES, data.frame(file = name, width_cm = w, height_cm = h))
}
TH <- theme_classic(base_size = 8) + theme(plot.title = element_text(size = 8, face = "bold"), plot.subtitle = element_text(size = 7),
  axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), legend.text = element_text(size = 7),
  plot.tag = element_text(size = 10, face = "bold"), plot.margin = margin(3, 4, 3, 3))
star <- function(f) ifelse(is.na(f), "", ifelse(f < 0.001, "***", ifelse(f < 0.01, "**", ifelse(f < 0.05, "*", ""))))
de <- function(nm) { d <- read.csv(file.path(R, paste0(nm, "_edgeR_all.csv")), stringsAsFactors = FALSE); d[!is.na(d$symbol) & !duplicated(d$symbol), ] }
nlog <- read.csv(file.path(R, "contrast_sample_sizes.csv"), stringsAsFactors = FALSE)
nof <- function(nm) { s <- strsplit(nlog$n[match(nm, nlog$contrast)], " ")[[1]]; k <- sub("=.*", "", s); v <- sub(".*=", "", s)
  if (length(s) == 1) paste0(v, " pairs") else paste(ifelse(k == "donor", paste("Donor", v), paste(k, v)), collapse = ", ") }
CTLAB <- c(CM = "Cardiomyocytes", EC = "Endothelial cells")
ST <- c("Up: FDR < 0.05, |log2FC| >= 1", "Up: FDR < 0.05, |log2FC| < 1", "Down: FDR < 0.05, |log2FC| >= 1", "Down: FDR < 0.05, |log2FC| < 1", "Not significant (FDR >= 0.05)")
STCOL <- setNames(c("#D62728", "#F4A3A3", "#1F77B4", "#A6CEE3", "grey85"), ST)

volc <- function(d, title, n, xlab = "log2 fold change (DCM / donor)") {
  d$nl <- -log10(pmax(d$FDR, 1e-300))
  d$st <- factor(ifelse(d$FDR >= 0.05, ST[5], ifelse(d$logFC > 0, ifelse(d$logFC >= 1, ST[1], ST[2]), ifelse(d$logFC <= -1, ST[3], ST[4]))), ST)
  lab <- d[(d$symbol %in% PDE & d$FDR < 0.05) | (d$symbol %in% MECH & d$FDR < 0.05 & abs(d$logFC) >= 1), ]
  lab$kind <- factor(ifelse(lab$symbol %in% PDE, "PDE", "Mechanosensitive list"), c("PDE", "Mechanosensitive list"))
  nup <- sum(d$FDR < 0.05 & d$logFC > 0); ndn <- sum(d$FDR < 0.05 & d$logFC < 0)
  ggplot(d, aes(logFC, nl)) + geom_point(aes(colour = st), size = 0.35, alpha = 0.6, stroke = 0) +
    scale_colour_manual(values = STCOL, breaks = ST, drop = FALSE, name = NULL) +
    geom_point(data = lab, aes(fill = kind), shape = 21, size = 1.5, colour = "black", stroke = 0.3) +
    scale_fill_manual(values = c(PDE = "#F2C14E", `Mechanosensitive list` = "#7E6148"), name = NULL, drop = FALSE) +
    geom_text_repel(data = lab, aes(label = symbol, fontface = ifelse(kind == "PDE", "bold", "plain")), size = 6.75 / .pt,
                    max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, box.padding = 0.3, seed = 1) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3) + geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.3) +
    TH + guides(colour = guide_legend(order = 1, ncol = 2, override.aes = list(size = 2.2, alpha = 1)),
                fill = guide_legend(order = 2, ncol = 1, override.aes = list(size = 2.2))) +
    labs(title = title, subtitle = sprintf("%s; %d up, %d down (FDR < 0.05)", n, nup, ndn), x = xlab, y = "-log10 FDR")
}
LEGTH <- theme(legend.position = "bottom", legend.box = "horizontal", legend.key.size = unit(0.3, "cm"), legend.spacing.x = unit(0.1, "cm"),
               legend.margin = margin(0, 0, 0, 0))
# patchwork 1.3.0 is incompatible with ggplot2 4.0 here, so panels are combined with gridExtra:
# panel letters via ggplot's own tag, one shared legend taken from the first panel and placed below.
lay <- function(ps, ncol) {
  ps <- Map(function(p, l) p + labs(tag = l) + theme(plot.tag.position = c(0.01, 0.99)), ps, letters[seq_along(ps)])
  g <- ggplotGrob(ps[[1]] + LEGTH); leg <- g$grobs[[which(g$layout$name == "guide-box-bottom")]]
  panels <- lapply(ps, function(p) ggplotGrob(p + theme(legend.position = "none")))
  arrangeGrob(arrangeGrob(grobs = panels, ncol = ncol), leg, ncol = 1, heights = unit.c(unit(1, "null"), sum(leg$heights) + unit(2, "mm")))
}

pdebar <- function(ct) {
  b <- do.call(rbind, lapply(c("LV", "RV"), function(rg) { d <- de(paste0(ct, "_", rg, "_DCM_vs_donor"))
    x <- d[match(PDE, d$symbol), c("symbol", "logFC", "FDR")]; x$symbol <- PDE; x$region <- rg; x }))
  b$sig <- !is.na(b$FDR) & b$FDR < 0.05; b$st <- star(b$FDR); b$symbol <- factor(b$symbol, PDE)
  ggplot(b, aes(symbol, logFC, fill = region, alpha = sig)) + geom_col(position = position_dodge(0.8), width = 0.72, colour = "grey30", linewidth = 0.2) +
    geom_text(aes(label = st, y = logFC + ifelse(logFC >= 0, 0.06, -0.25), group = region), position = position_dodge(0.8), size = 7 / .pt, alpha = 1) +
    scale_alpha_manual(values = c(`FALSE` = 0.3, `TRUE` = 1), guide = "none") + scale_fill_manual(values = REG) + geom_hline(yintercept = 0, linewidth = 0.3) +
    TH + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", legend.key.size = unit(0.3, "cm")) +
    labs(title = paste0(CTLAB[ct], ": PDE family, DCM vs donor"), subtitle = "Faded = FDR >= 0.05; no bar = not tested", x = NULL, y = "log2FC (DCM / donor)", fill = NULL)
}

for (ct in c("CM", "EC")) {
  fn <- ifelse(ct == "CM", "Fig4", "Fig5")
  ps <- lapply(c("LV", "RV"), function(rg) { nm <- paste0(ct, "_", rg, "_DCM_vs_donor")
    volc(de(nm), paste0(CTLAB[ct], ", ", rg, ": DCM vs donor"), nof(nm)) })
  save2(lay(ps, 2), paste0(fn, "ab_", ct, "_volcano_LV_RV"), 14.6, 9)
  save2(pdebar(ct), paste0(fn, "c_", ct, "_PDE_bar"), 14.6, 6.5)
}
ps <- list()
for (ct in c("CM", "EC")) for (g in c("donor", "DCM")) { nm <- paste0(ct, "_", g, "_LV_vs_RV")
  ps[[length(ps) + 1]] <- volc(de(nm), paste0(CTLAB[ct], ", ", g, ": LV vs RV"), nof(nm), "log2 fold change (LV / RV)") }
save2(lay(ps, 2), "Fig6_LV_vs_RV_volcano", 14.6, 16)
write.csv(SIZES, file.path(OUT, "figure_sizes_cm.csv"), row.names = FALSE)
cat("done\n")
