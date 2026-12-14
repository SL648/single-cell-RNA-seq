# Chapter 3 Fig 10 (enrichment) and Fig 11 (STRING hypothesis network).
# Run from CM_EC/region_fixed_2026Dec. Output: chapter3_figures_2026Dec/
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2); library(patchwork)
  library(httr); library(igraph); library(ggraph)
})
OUT <- "chapter3_figures_2026Dec"; DD <- file.path(OUT, "data"); dir.create(DD, showWarnings = FALSE)
save2 <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
}
LFC <- if (length(commandArgs(TRUE))) as.numeric(commandArgs(TRUE)[1]) else 1
SUF <- if (LFC == 1) "" else paste0("_lfc", LFC)
KEY <- "mechan|cytoskelet|\bactin\b|extracellular matrix|collagen|focal adhesion|integrin|cell-substrate|adhesion|sarcomer|Z disc|myofibril|cAMP|adrenergic|muscle contraction|stress fiber|basement membrane"

# ---------------- F10 enrichment: CM LV DCM vs donor ----------------
d <- read.csv("results_broad/CM_LV_DCM_vs_donor_edgeR_all.csv", stringsAsFactors = FALSE)
d$ens <- sub("\\..*", "", d$ensembl)
ent <- AnnotationDbi::mapIds(org.Hs.eg.db, d$ens, "ENTREZID", "ENSEMBL", multiVals = "first")
d$entrez <- unname(ent)
bg <- unique(na.omit(d$entrez))
sets <- list(up = unique(na.omit(d$entrez[d$FDR < 0.05 & d$logFC >= LFC])), down = unique(na.omit(d$entrez[d$FDR < 0.05 & d$logFC <= -LFC])))
message("up ", length(sets$up), " down ", length(sets$down), " background ", length(bg))
res <- list()
for (dir in names(sets)) for (ont in c("BP", "MF", "CC")) {
  e <- enrichGO(sets[[dir]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont, universe = bg,
                pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
  if (!is.null(e) && nrow(e@result)) { r <- e@result; r <- r[r$p.adjust < 0.05, ]; if (nrow(r)) { r$direction <- dir; r$source <- paste0("GO ", ont); res[[paste(dir, ont)]] <- r } }
}
kegg_ok <- TRUE
for (dir in names(sets)) {
  e <- tryCatch(enrichKEGG(sets[[dir]], organism = "hsa", universe = bg, pvalueCutoff = 0.05), error = function(e) { kegg_ok <<- FALSE; NULL })
  if (!is.null(e) && nrow(e@result)) { r <- e@result; r <- r[r$p.adjust < 0.05, ]; if (nrow(r)) { r$direction <- dir; r$source <- "KEGG"; res[[paste(dir, "KEGG")]] <- r } }
}
message("KEGG reachable: ", kegg_ok)
E <- do.call(rbind, lapply(res, function(r) r[, intersect(c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count", "direction", "source"), names(r))]))
E$highlight <- grepl(KEY, E$Description, ignore.case = TRUE)
write.csv(E, file.path(OUT, paste0("Table_enrichment_CM_LV_DCM_vs_donor", SUF, ".csv")), row.names = FALSE)
# plot: per source x direction, top 6 terms + all highlighted terms within top 25, by p.adjust
E$gr <- sapply(strsplit(E$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
pick <- do.call(rbind, lapply(split(E, paste(E$source, E$direction)), function(x) {
  x <- x[order(x$p.adjust), ]; x[unique(c(head(seq_len(nrow(x)), 6), head(which(x$highlight & seq_len(nrow(x)) <= 25), 4))), ] }))
pick$label <- ifelse(nchar(pick$Description) > 55, paste0(substr(pick$Description, 1, 52), "..."), pick$Description)
pick$label <- factor(paste(pick$label, pick$source, pick$direction, sep = "@@"))
pick$direction <- factor(pick$direction, c("up", "down"), c("Up in DCM", "Down in DCM"))
F10 <- ggplot(pick, aes(-log10(p.adjust), reorder(label, -log10(p.adjust)))) +
  geom_point(aes(size = Count, colour = highlight)) +
  scale_colour_manual(values = c(`TRUE` = "#E64B35", `FALSE` = "grey40"), labels = c(`TRUE` = "Mechanotransduction / cytoskeleton / ECM / cAMP", `FALSE` = "Other"), name = NULL) +
  scale_y_discrete(labels = function(x) sub("@@.*", "", x)) +
  facet_grid(source ~ direction, scales = "free", space = "free_y") + theme_bw(base_size = 8) +
  theme(strip.text.y = element_text(angle = 0), legend.position = "bottom") +
  labs(x = "-log10 adjusted p", y = NULL, title = paste0("Cardiomyocytes, LV DCM vs donor: over-representation (FDR < 0.05, |log2FC| >= ", LFC, "; background = tested genes)"))
save2(F10, paste0("Fig10_enrichment_CM_LV_DCM_vs_donor", SUF), 12, 11)

# ---------------- F11 STRING hypothesis network ----------------
ML <- read.csv("mech_list_2026Dec/mech_main_list_FINAL.csv", stringsAsFactors = FALSE)
cx <- read.csv(file.path(DD, "coexpression_PDE_x_final_mech_adjusted.csv"), stringsAsFactors = FALSE)
coexp <- unique(cx$mech[cx$ct == "CM" & grepl("^PDE4", cx$pde) & cx$FDR < 0.05])
cmde <- ML$gene[!is.na(ML$CM_LV_DCM_vs_donor_FDR) & ML$CM_LV_DCM_vs_donor_FDR < 0.05]
ipms_overlap <- ML$gene[as.character(ML$in_IPMS) %in% c("TRUE", "True")]
nodes <- unique(na.omit(c("PDE4A", "PDE4B", "PDE4D", coexp, cmde, ipms_overlap)))
ann <- data.frame(gene = nodes, stringsAsFactors = FALSE)
ann$PDE4 <- grepl("^PDE4", ann$gene)
ann$coexpressed_with_PDE4 <- ann$gene %in% coexp
ann$DE_CM_LV <- ann$gene %in% c(cmde, "PDE4A")
ann$IPMS <- ann$gene %in% c(ipms_overlap)
ann$both_transcriptomics_and_IPMS <- ann$IPMS & (ann$coexpressed_with_PDE4 | ann$DE_CM_LV)
write.csv(ann, file.path(OUT, "Table_STRING_input_nodes.csv"), row.names = FALSE)
writeLines(nodes, file.path(OUT, "STRING_input_paste.txt"))
net <- tryCatch({
  r <- POST("https://string-db.org/api/tsv/network", body = list(identifiers = paste(nodes, collapse = "\r"), species = 9606,
                                                                   required_score = 400, caller_identity = "thesis_analysis"), encode = "form", timeout(60))
  stop_for_status(r); read.delim(text = content(r, "text", encoding = "UTF-8"), stringsAsFactors = FALSE)
}, error = function(e) { message("STRING API failed: ", conditionMessage(e)); NULL })
if (!is.null(net) && nrow(net)) {
  write.csv(net, file.path(OUT, "Table_STRING_edges_score400.csv"), row.names = FALSE)
  ver <- tryCatch(content(GET("https://string-db.org/api/json/version", timeout(30)))[[1]]$string_version, error = function(e) NA)
  e <- unique(net[, c("preferredName_A", "preferredName_B", "score")])
  g <- graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = unique(c(nodes, e$preferredName_A, e$preferredName_B))))
  g <- simplify(g, edge.attr.comb = list(score = "max"))
  V(g)$role <- ifelse(ann$PDE4[match(V(g)$name, ann$gene)], "PDE4",
               ifelse(ann$both_transcriptomics_and_IPMS[match(V(g)$name, ann$gene)], "transcriptomics + IP-MS",
               ifelse(ann$IPMS[match(V(g)$name, ann$gene)], "IP-MS only",
               ifelse(ann$coexpressed_with_PDE4[match(V(g)$name, ann$gene)], "co-expressed with PDE4 (CM)", "DE in CM LV DCM"))))
  V(g)$role[is.na(V(g)$role)] <- "DE in CM LV DCM"
  V(g)$deg <- degree(g)
  set.seed(3)
  F11 <- ggraph(g, layout = "fr") + geom_edge_link(aes(alpha = score, width = score), colour = "grey55") +
    scale_edge_width(range = c(0.2, 1.4), guide = "none") + scale_edge_alpha(range = c(0.25, 0.9), name = "STRING score") +
    geom_node_point(aes(fill = role, size = deg), shape = 21, colour = "black") +
    scale_fill_manual(values = c(PDE4 = "#F2C14E", `transcriptomics + IP-MS` = "#E64B35", `IP-MS only` = "#F39B7F",
                                 `co-expressed with PDE4 (CM)` = "#3C5488", `DE in CM LV DCM` = "#8491B4"), name = NULL) +
    scale_size(range = c(2.5, 8), guide = "none") +
    geom_node_text(aes(label = name, fontface = ifelse(role == "PDE4", "bold", "plain")), repel = TRUE, size = 3) +
    theme_void(base_size = 10) + theme(legend.position = "right") +
    labs(title = "Hypothesis network: PDE4 and candidate mechanosensitive partners",
         subtitle = paste0("STRING ", ifelse(is.na(ver), "", paste0("v", ver, " ")), "physical + functional associations, combined score >= 0.4; ",
                           sum(degree(g) == 0), " input genes without edges shown unconnected"))
  save2(F11, "Fig11_STRING_hypothesis_network", 11, 9)
  img <- tryCatch(POST("https://string-db.org/api/highres_image/network", body = list(identifiers = paste(nodes, collapse = "\r"),
                  species = 9606, required_score = 400, caller_identity = "thesis_analysis"), encode = "form", timeout(60)), error = function(e) NULL)
  if (!is.null(img) && status_code(img) == 200) writeBin(content(img, "raw"), file.path(OUT, "Fig11_STRING_native_image.png"))
  message("STRING edges: ", nrow(e), " | version ", ver)
}
message("Done")
