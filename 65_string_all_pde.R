# Fig11 variant: STRING network with the whole PDE family (15 genes) + the same mechanosensitive candidate nodes as Fig11.
# Run from CM_EC/region_fixed_2026Dec after 62_chapter3_enrichment_string.R. Output: chapter3_figures_2026Dec_v2/
suppressPackageStartupMessages({ library(ggplot2); library(httr); library(igraph); library(ggraph) })
OUT <- "chapter3_figures_2026Dec_v2"; V1 <- "chapter3_figures_2026Dec"; D2 <- file.path(OUT, "data")
save2 <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "cm")
}
PDE <- c("PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A")
ann <- read.csv(file.path(V1, "Table_STRING_input_nodes.csv"), stringsAsFactors = FALSE)
cand <- ann[!ann$PDE4, ]
nodes <- c(PDE, cand$gene)
writeLines(nodes, file.path(OUT, "STRING_input_allPDE_paste.txt"))
ver <- tryCatch(jsonlite::fromJSON(content(GET("https://version.string-db.org/api/json/version", timeout(30)), "text", encoding = "UTF-8"))$string_version[1], error = function(e) NA)
r <- POST("https://string-db.org/api/tsv/network", body = list(identifiers = paste(nodes, collapse = "\r"), species = 9606, required_score = 400,
          caller_identity = "thesis_analysis"), encode = "form", timeout(90))
stop_for_status(r); net <- read.delim(text = content(r, "text", encoding = "UTF-8"), stringsAsFactors = FALSE)
write.csv(net, file.path(OUT, "Table_STRING_edges_allPDE_score400.csv"), row.names = FALSE)
net$key <- apply(net[, c("preferredName_A", "preferredName_B")], 1, function(x) paste(sort(x), collapse = "|"))
ev <- aggregate(cbind(score, escore, dscore, tscore, ascore) ~ key, net, max)
ev$A <- sub("\\|.*", "", ev$key); ev$B <- sub(".*\\|", "", ev$key)
evclass <- function(m) factor(ifelse(m$escore > 0 & m$dscore > 0, "Experiments + curated databases", ifelse(m$escore > 0, "Experiments", ifelse(m$dscore > 0, "Curated databases",
                    "Text mining / co-expression only"))), c("Experiments + curated databases", "Experiments", "Curated databases", "Text mining / co-expression only"))
ev$evidence <- evclass(ev)
isP <- function(x) x %in% PDE
ev$type <- ifelse(isP(ev$A) & isP(ev$B), "PDE-PDE", ifelse(isP(ev$A) | isP(ev$B), "PDE-candidate", "candidate-candidate"))
pc <- ev[ev$type == "PDE-candidate", c("A", "B", "score", "escore", "dscore", "tscore", "ascore", "evidence")]
write.csv(pc, file.path(D2, "Fig11_allPDE_PDE_candidate_edges.csv"), row.names = FALSE)
print(table(ev$type)); print(pc[order(-pc$score), ])
g <- graph_from_data_frame(ev[, c("A", "B", "score", "evidence")], directed = FALSE, vertices = data.frame(name = unique(c(nodes, ev$A, ev$B))))
mt <- function(col) cand[[col]][match(V(g)$name, cand$gene)]
V(g)$role <- ifelse(grepl("^PDE4", V(g)$name), "PDE4", ifelse(isP(V(g)$name), "Other PDE", ifelse(mt("both_transcriptomics_and_IPMS"), "Transcriptomics + IP-MS",
             ifelse(mt("IPMS"), "IP-MS only", ifelse(mt("coexpressed_with_PDE4"), "Co-expressed with PDE4 (CM)", "DE in CM LV (DCM vs donor)")))))
V(g)$deg <- degree(g)
message("isolated nodes: ", paste(V(g)$name[V(g)$deg == 0], collapse = ", "))
set.seed(3); lay <- create_layout(g, layout = "fr")
NODEFILL <- scale_fill_manual(values = c(PDE4 = "#F2C14E", `Other PDE` = "#FFF2B3", `Transcriptomics + IP-MS` = "#E64B35", `IP-MS only` = "#F39B7F",
                                         `Co-expressed with PDE4 (CM)` = "#3C5488", `DE in CM LV (DCM vs donor)` = "#8491B4"), name = "Node (evidence source)")
nodes_layer <- list(geom_node_point(aes(fill = role, size = deg), shape = 21, colour = "black"), NODEFILL, scale_size(range = c(1.8, 5.5), guide = "none"),
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 3), order = 1)),
  geom_node_text(aes(label = name, fontface = ifelse(isP(name), "bold", "plain")), repel = TRUE, size = 2.6, seed = 1),
  theme_void(base_size = 8), theme(legend.position = "bottom", legend.box = "vertical", legend.title.position = "top", plot.title = element_text(size = 10), plot.subtitle = element_text(size = 8)))
nm <- "Edge: STRING combined score (0.4 medium, 0.7 high, 0.9 highest confidence)"
p <- ggraph(lay) + geom_edge_link(aes(width = score, colour = score)) +
  scale_edge_width(range = c(0.2, 1.6), limits = c(0.4, 1), breaks = c(0.4, 0.55, 0.7, 0.9), name = nm) +
  scale_edge_colour_gradient(low = "grey80", high = "grey10", limits = c(0.4, 1), breaks = c(0.4, 0.55, 0.7, 0.9), guide = "legend", name = nm) +
  nodes_layer + labs(title = "PDE family and candidate mechanosensitive partners",
                     subtitle = paste0("STRING v", ver, ", Homo sapiens; all associations with combined score >= 0.4; unconnected nodes shown"))
save2(p, "Fig11c_STRING_allPDE_network_by_score", 16, 18)
p <- ggraph(lay) + geom_edge_link(aes(colour = evidence), width = 0.6, alpha = 0.85) +
  scale_edge_colour_manual(values = c(`Experiments + curated databases` = "#C2185B", Experiments = "#F06292", `Curated databases` = "#00ACC1", `Text mining / co-expression only` = "grey75"),
                           name = "Edge: evidence behind the association", drop = FALSE, breaks = c("Experiments + curated databases", "Experiments", "Curated databases", "Text mining / co-expression only"), guide = guide_legend(ncol = 2, order = 2)) +
  nodes_layer + labs(title = "PDE family network, edges coloured by STRING evidence channel",
                     subtitle = paste0("STRING v", ver, "; combined score >= 0.4; 'Experiments' = experimentally determined interaction score > 0"))
save2(p, "Fig11d_STRING_allPDE_network_by_evidence", 16, 18)
message("done")
