# Combined Donor | DCM dot plot as used in the thesis (same values as script 64). Usage: Rscript 69_... [values.csv] [out.png]
suppressPackageStartupMessages(library(ggplot2))
a <- commandArgs(TRUE)
IN <- if (length(a) >= 1) a[1] else "chapter3_figures_2026Dec_v2/data/Fig3_dotplot_values.csv"
OUT <- if (length(a) >= 2) a[2] else "chapter3_figures_2026Dec_v2/Fig3_mechanosensitive_dotplot_combined.png"
x <- read.csv(IN, stringsAsFactors = FALSE)
lv <- c("Cyto-\nskeleton" = "Cytoskeleton", "Sarcomere /\nZ-disc" = "Sarcomere / Z-disc", "Intercalated\ndisc" = "Intercalated disc",
        "Focal\nadhesion" = "Focal adhesion", "ECM /\nintegrin" = "ECM / integrin", "Ion\nchannel" = "Ion channel", "Nucleus" = "Nucleus")
x$category <- factor(lv[x$category], lv)
x$gene <- factor(x$gene, rev(sort(unique(x$gene))))
x$group <- factor(x$group, c("Donor", "DCM")); x$col <- factor(x$col, c("CM LV", "CM RV", "EC LV", "EC RV"))
p <- ggplot(x, aes(col, gene)) + geom_point(aes(size = pmin(pct, 60), colour = sc)) +
  scale_size_continuous(range = c(0.8, 4.0), limits = c(0, 60), breaks = c(5, 20, 40, 60), name = "% nuclei\nexpressing") +
  scale_colour_gradientn(colours = c("#FFF3B0", "#F4A259", "#D1495B", "#67000D"), limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), name = "Mean expression\n(scaled 0-1)") +
  facet_grid(category ~ group, scales = "free_y", space = "free_y") + theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25), strip.background = element_rect(fill = "grey93", colour = NA),
        strip.text.x = element_text(size = 8, face = "bold"), strip.text.y = element_text(angle = 0, size = 6.5, hjust = 0),
        axis.text.y = element_text(size = 6.5, face = "italic"), axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
        legend.position = "bottom", legend.title = element_text(size = 7), legend.text = element_text(size = 6.5)) +
  labs(x = NULL, y = NULL)
ggsave(OUT, p, width = 1724, height = 2362, units = "px", dpi = 300, bg = "white")
