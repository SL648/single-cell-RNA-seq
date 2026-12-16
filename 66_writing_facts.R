# Collect facts for writing Chapter 3 Methods/Results into chapter3_figures_2026Dec_v2/writing_facts.txt
# Run from CM_EC/region_fixed_2026Dec. Reads existing outputs only (plus one extra LMM interaction test).
suppressPackageStartupMessages({ library(edgeR); library(lme4) })
V1 <- "chapter3_figures_2026Dec"; V2 <- "chapter3_figures_2026Dec_v2"; R <- "results_broad"
OUTF <- file.path(V2, "writing_facts.txt"); con <- file(OUTF, "w", encoding = "UTF-8")
w <- function(...) writeLines(paste0(...), con)
s3 <- function(x) ifelse(is.na(x), "NA", formatC(signif(x, 3), format = "g", digits = 3))
H <- function(t) { w(""); w(strrep("=", 90)); w(t); w(strrep("=", 90)) }
PDE <- c("PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE5A", "PDE7A", "PDE8A", "PDE8B", "PDE9A")
ML <- read.csv("mech_list_2026Dec/mech_main_list_FINAL.csv", stringsAsFactors = FALSE); MECH <- ML$gene
de <- function(nm) { f <- file.path(R, paste0(nm, "_edgeR_all.csv")); if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE); d[!is.na(d$symbol) & !duplicated(d$symbol), ] }
nlog <- read.csv(file.path(R, "contrast_sample_sizes.csv"), stringsAsFactors = FALSE)
nof <- function(nm) nlog$n[match(nm, nlog$contrast)]
glist <- function(d, genes, lfc = 0) { x <- d[d$symbol %in% genes & d$FDR < 0.05 & abs(d$logFC) >= lfc, ]; x <- x[order(x$FDR), ]
  if (!nrow(x)) return("none"); paste(sprintf("%s %s (FDR %s)", x$symbol, ifelse(x$logFC > 0, paste0("+", s3(x$logFC)), s3(x$logFC)), s3(x$FDR)), collapse = "; ") }
degcount <- function(d) sprintf("FDR<0.05: %d up / %d down; FDR<0.05 & |log2FC|>=1: %d up / %d down; genes tested: %d",
  sum(d$FDR < 0.05 & d$logFC > 0), sum(d$FDR < 0.05 & d$logFC < 0), sum(d$FDR < 0.05 & d$logFC >= 1), sum(d$FDR < 0.05 & d$logFC <= -1), nrow(d))

w("Chapter 3 writing facts (generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), ") from CM_EC/region_fixed_2026Dec_noIPMS")
w("Numbers rounded to 3 significant figures. logFC = log2 fold change. FDR = Benjamini-Hochberg (edgeR topTags).")

# ---------------- 1 software ----------------
H("1. SOFTWARE, DATA FILE, STRING PARAMETERS")
w("R ", R.version$major, ".", R.version$minor, " (Rscript, Windows)")
for (p in c("edgeR", "limma", "Matrix", "org.Hs.eg.db", "AnnotationDbi", "clusterProfiler", "enrichplot", "ReactomePA", "lme4", "lmerTest", "rmcorr", "ggplot2", "ggrepel", "patchwork", "scales", "ggraph", "igraph", "httr", "jsonlite", "STRINGdb", "readxl"))
  w("  ", p, ": ", tryCatch(as.character(packageVersion(p)), error = function(e) "not installed / not used"))
w("Python facts are appended by the shell step below (section 1b).")
w("Notes:")
w("  - lmerTest NOT used (not installed). Mixed models: lme4::lmer (REML = FALSE), p from likelihood-ratio test (anova(m0, m1)).")
w("  - rmcorr computed with an in-house implementation of the Bakdash & Marusich repeated-measures correlation (ANCOVA with donor as factor; F-test), not the rmcorr package.")
w("  - ReactomePA NOT used in the 2026Dec rebuild (GO BP/CC/MF via enrichGO + KEGG via enrichKEGG, online KEGG).")
w("  - STRINGdb package NOT used; STRING REST API via httr.")
w("  - STRING: version 12.5 (https://version.string-db.org/api/json/version). Endpoint POST https://string-db.org/api/tsv/network, identifiers joined by carriage return,")
w("    species = 9606, required_score = 400, network_type not set (= default 'functional'), caller_identity = 'thesis_analysis'.")
w("  - scanpy/anndata NOT used in the 2026Dec rebuild. All reading of the h5ad was done with h5py (chunked CSR reads of raw/X); figures drawn in R/ggplot2.")
w("  - Data file for ALL steps (pseudobulk, UMAP export, dot-plot summaries, metadata): E:/PhD/Science_single_cell/Science_single_cell.h5ad")
w("    raw/X shape 881,081 nuclei x 33,145 genes (raw UMI counts used for pseudobulk and dot plots); obsm/X_umap (881,081 x 2, embedding inherited from the atlas).")
w("    NB the old thesis text says 33,234 genes; the file used here has 33,145 features.")
w("  - Dot-plot expression: per nucleus log1p(count / total UMI x 1e4) computed from raw/X; % detected = nuclei with >= 1 UMI.")
w("  - Pseudobulk: raw/X summed per donor x sampled tissue, then collapsed to donor x region (LV = LV free wall + septum + apex; RV = RV free wall); keep donor x region with >= 100 nuclei of the cell type.")
w("  - edgeR: DGEList -> filterByExpr(group) -> calcNormFactors (TMM) -> estimateDisp -> glmQLFit -> glmQLFTest; topTags(n = Inf).")
w("    DCM vs donor (per region) and genotype contrasts: ~ group + sex (sex dropped if rank-deficient). Paired LV vs RV: ~ donor_id + region (donors with both regions), coefficient region.")

# ---------------- 2 legends ----------------
H("2. FIGURE FILES (v2, in order) AND figure_legends.md (verbatim)")
sz <- read.csv(file.path(V2, "data", "figure_sizes_cm.csv"), stringsAsFactors = FALSE)
sz <- rbind(sz, data.frame(file = c("Fig11c_STRING_allPDE_network_by_score", "Fig11d_STRING_allPDE_network_by_evidence"), width_cm = 16, height_cm = 18))
ord <- c(grep("^Data", sz$file), grep("^Fig", sz$file)); sz <- sz[ord, ]
sz <- sz[order(!grepl("^Data", sz$file), as.numeric(sub("^(Data|Fig)([0-9]+).*", "\\2", sz$file)), sz$file), ]
for (i in seq_len(nrow(sz))) w(sprintf("  %-50s %4.1f x %4.1f cm  (.png 300 dpi + .pdf)", sz$file[i], sz$width_cm[i], sz$height_cm[i]))
w(""); w("----- figure_legends.md -----")
writeLines(readLines(file.path(V2, "figure_legends.md"), encoding = "UTF-8"), con)
w("----- end figure_legends.md -----")

# ---------------- 3a data overview ----------------
H("3a. DATA OVERVIEW")
dt <- read.csv(file.path(V2, "data", "donor_table.csv"), stringsAsFactors = FALSE)
w("Donors total: ", nrow(dt))
w("By disease: ", paste(names(table(dt$disease)), table(dt$disease), sep = " = ", collapse = "; "))
w("By sex: ", paste(names(table(dt$sex)), table(dt$sex), sep = " = ", collapse = "; "))
tb <- table(dt$disease, dt$sex); for (r in rownames(tb)) w("  ", r, ": female ", tb[r, "female"], ", male ", tb[r, "male"])
w("By primary genetic diagnosis (all diseases): ", paste(names(sort(table(dt$genotype), decreasing = TRUE)), sort(table(dt$genotype), decreasing = TRUE), sep = " = ", collapse = "; "))
x <- dt[dt$disease == "dilated cardiomyopathy", ]; w("Within DCM only: ", paste(names(sort(table(x$genotype), decreasing = TRUE)), sort(table(x$genotype), decreasing = TRUE), sep = " = ", collapse = "; "))
x <- dt[dt$disease == "arrhythmogenic right ventricular cardiomyopathy", ]; w("Within ARVC: ", paste(names(table(x$genotype)), table(x$genotype), sep = " = ", collapse = "; "))
nr <- read.csv(file.path(V2, "data", "nuclei_by_region.csv"), stringsAsFactors = FALSE)
w("Nuclei by region: ", paste(names(tapply(nr$n_nuclei, nr$Region_x, sum)), tapply(nr$n_nuclei, nr$Region_x, sum), sep = " = ", collapse = "; "))
w("Nuclei by sampled tissue: ", paste(names(tapply(nr$n_nuclei, nr$tissue, sum)), tapply(nr$n_nuclei, nr$tissue, sum), sep = " = ", collapse = "; "))
w("Nuclei by tissue x disease (n donors):"); for (i in seq_len(nrow(nr))) w(sprintf("  %-26s %-50s %7d nuclei (%d donors)", nr$tissue[i], nr$disease[i], nr$n_nuclei[i], nr$n_donors[i]))
sc <- read.csv(file.path(V1, "data", "sample_counts.csv"), stringsAsFactors = FALSE)
w("Nuclei per cell type (all diseases): "); ct <- tapply(sc$n_nuclei, sc$cell_type, sum); for (k in names(sort(ct, decreasing = TRUE))) w("  ", k, ": ", ct[k])
for (k in c("cardiac muscle cell", "endothelial cell")) { y <- sc[sc$cell_type == k, ]
  w(k, " nuclei by group x region: ", paste(paste(y$group, y$Region_x), y$n_nuclei, sep = " = ", collapse = "; ")) }
w("Pseudobulk samples after >= 100-nuclei filter (donor x region):")
for (k in c("CM", "EC")) { m <- read.csv(file.path(R, paste0(k, "_region_pseudobulk_meta.csv")), stringsAsFactors = FALSE)
  t2 <- table(m$disease2, m$region); for (g in rownames(t2)) w("  ", k, " ", g, ": LV ", t2[g, "LV"], ", RV ", t2[g, "RV"])
  w("  ", k, " donor+DCM total samples = ", sum(m$disease2 %in% c("donor", "DCM")), " from ", length(unique(m$donor_id[m$disease2 %in% c("donor", "DCM")])), " donors") }
w("Contrast sample sizes (edgeR):"); for (i in seq_len(nrow(nlog))) w("  ", nlog$contrast[i], ": ", nlog$n[i])

# ---------------- 3b dot plots ----------------
H("3b. FIG2 / FIG3 DOT PLOTS (mean over donors; groups with >= 20 nuclei)")
d2 <- read.csv(file.path(V2, "data", "Fig2_dotplot_values.csv"), stringsAsFactors = FALSE)
w("Fig2: cell type with highest mean expression per PDE (donor LV), with % nuclei detected there and in CM / EC:")
for (g in PDE) { x <- d2[d2$gene == g & d2$group == "Donor" & d2$Region_x == "LV", ]; if (!nrow(x)) next; b <- x[which.max(x$expr), ]
  cm <- x[x$ct == "Cardiomyocyte", ]; ec <- x[x$ct == "Endothelial", ]
  w(sprintf("  %-6s top: %-13s (%s%%) | CM %s%% detected, mean lognorm %s | EC %s%%, %s", g, b$ct, s3(b$pct), s3(cm$pct), s3(cm$expr), s3(ec$pct), s3(ec$expr))) }
w("PDEs ranked by mean expression in CM donor LV: ", paste(d2$gene[d2$group == "Donor" & d2$Region_x == "LV" & d2$ct == "Cardiomyocyte"][order(-d2$expr[d2$group == "Donor" & d2$Region_x == "LV" & d2$ct == "Cardiomyocyte"])], collapse = ", "))
w("PDEs ranked by mean expression in EC donor LV: ", paste(d2$gene[d2$group == "Donor" & d2$Region_x == "LV" & d2$ct == "Endothelial"][order(-d2$expr[d2$group == "Donor" & d2$Region_x == "LV" & d2$ct == "Endothelial"])], collapse = ", "))
d3 <- read.csv(file.path(V2, "data", "Fig3_dotplot_values.csv"), stringsAsFactors = FALSE)
x <- d3[d3$group == "Donor" & d3$Region_x == "LV", ]
cmx <- x[x$cell_type == "cardiac muscle cell", ]; ecx <- x[x$cell_type == "endothelial cell", ]; mm <- merge(cmx[, c("gene", "pct", "expr")], ecx[, c("gene", "pct", "expr")], by = "gene", suffixes = c("_CM", "_EC"))
w("Fig3 (donor LV): genes with higher mean expression in CM than EC (", sum(mm$expr_CM > mm$expr_EC), "/", length(MECH), "): ", paste(mm$gene[mm$expr_CM > mm$expr_EC], collapse = ", "))
w("  higher in EC: ", paste(mm$gene[mm$expr_CM <= mm$expr_EC], collapse = ", "))
w("  % nuclei detected, donor LV, CM vs EC:"); for (i in order(-mm$pct_CM)) w(sprintf("    %-7s CM %5s%%  EC %5s%%", mm$gene[i], s3(mm$pct_CM[i]), s3(mm$pct_EC[i])))
for (gg in c("PDE4A", "FLNA")) for (k in c("Donor", "DCM")) for (rg in c("LV", "RV")) {
  src <- if (gg == "PDE4A") d2[d2$ct %in% c("Cardiomyocyte", "Endothelial"), ] else d3
  y <- src[src$gene == gg & src$group == k & src$Region_x == rg, ]
  lab <- if ("ct" %in% names(y) && gg == "PDE4A") y$ct else y$cell_type
  w(sprintf("  %s %s %s: %s", gg, k, rg, paste(lab, paste0(s3(y$pct), "%"), collapse = "; "))) }

# ---------------- 3c Fig4/5 ----------------
H("3c. FIG4 / FIG5: DCM vs DONOR (pseudobulk edgeR)")
for (ct in c("CM", "EC")) for (rg in c("LV", "RV")) { nm <- paste0(ct, "_", rg, "_DCM_vs_donor"); d <- de(nm)
  w(nm, " (", nof(nm), ")"); w("  ", degcount(d))
  w("  Significant PDEs (FDR<0.05, any logFC): ", glist(d, PDE))
  w("  PDEs not significant: ", paste(sprintf("%s %s (FDR %s)", d$symbol[d$symbol %in% PDE & d$FDR >= 0.05], s3(d$logFC[d$symbol %in% PDE & d$FDR >= 0.05]), s3(d$FDR[d$symbol %in% PDE & d$FDR >= 0.05])), collapse = "; "))
  w("  PDEs not tested (filtered): ", paste(setdiff(PDE, d$symbol), collapse = ", "))
  w("  Mech genes FDR<0.05 & |logFC|>=1: ", glist(d, MECH, 1))
  w("  Mech genes FDR<0.05 (any logFC): ", glist(d, MECH))
  w("  FLNA: logFC ", s3(d$logFC[d$symbol == "FLNA"]), ", FDR ", s3(d$FDR[d$symbol == "FLNA"]), " | FLNC: logFC ", s3(d$logFC[d$symbol == "FLNC"]), ", FDR ", s3(d$FDR[d$symbol == "FLNC"]), " | LMNA: logFC ", s3(d$logFC[d$symbol == "LMNA"]), ", FDR ", s3(d$FDR[d$symbol == "LMNA"])) }
w("Free-wall-only sensitivity (results_freewall, LV = 'heart left ventricle' tissue only):")
for (ct in c("CM", "EC")) { f <- file.path("results_freewall", paste0(ct, "_LV_DCM_vs_donor_edgeR_all.csv")); if (!file.exists(f)) next
  d <- read.csv(f, stringsAsFactors = FALSE); d <- d[!is.na(d$symbol) & !duplicated(d$symbol), ]
  w("  ", ct, " LV free wall DCM vs donor: ", degcount(d)); w("    PDEs FDR<0.05: ", glist(d, PDE)) }

# ---------------- 3d Fig6 ----------------
H("3d. FIG6: PAIRED LV vs RV (~ donor + region; logFC > 0 = higher in LV)")
for (ct in c("CM", "EC")) for (g in c("donor", "DCM")) { nm <- paste0(ct, "_", g, "_LV_vs_RV"); d <- de(nm)
  w(nm, " (", nof(nm), ")"); w("  ", degcount(d)); w("  Significant PDEs: ", glist(d, PDE)); w("  Mech genes FDR<0.05 & |logFC|>=1: ", glist(d, MECH, 1)); w("  Mech genes FDR<0.05 (any): ", glist(d, MECH)) }

# ---------------- 3e/f Fig7/8 ----------------
H("3e/3f. FIG7 / FIG8: GENOTYPE CONTRASTS (LV; RV given briefly)")
GENO <- c("TTN", "RBM20", "LMNA", "PVneg")
for (ct in c("CM", "EC")) for (rg in c("LV", "RV")) for (cn in c(paste0(GENO, "_vs_donor"), paste0(setdiff(GENO, "PVneg"), "_vs_PVneg"))) {
  nm <- paste0(ct, "_", rg, "_", cn); d <- de(nm); if (is.null(d)) { w(nm, ": not run"); next }
  w(nm, " (", nof(nm), "): ", sprintf("%d DEGs FDR<0.05 (%d up / %d down)", sum(d$FDR < 0.05), sum(d$FDR < 0.05 & d$logFC > 0), sum(d$FDR < 0.05 & d$logFC < 0)))
  w("    PDEs FDR<0.05: ", glist(d, PDE)); w("    Mech FDR<0.05: ", glist(d, MECH)) }

# ---------------- 3g Fig9 ----------------
H("3g. FIG9: CO-EXPRESSION, PDE4A-FLNA")
w("Method (Fig9a, script 61): CM and EC pseudobulk, donor + DCM, LV and RV samples (CM n = 109, EC n = 108); TMM log2 CPM (prior.count 1);")
w("  genes with mean CPM >= 1; each gene's log2 CPM regressed on disease + region + sex (lm), Spearman correlation of residuals for every PDE x list-gene pair;")
w("  BH FDR across all PDE x gene pairs within cell type. No 'robust' filter in Fig9a itself.")
w("  Earlier robust criterion (script 30, applied to the previous 50-gene literature list): FDR<0.05 in the adjusted set AND same sign of rho in donor-only and DCM-only subsets.")
cx <- read.csv(file.path(V1, "data", "coexpression_PDE_x_final_mech_adjusted.csv"), stringsAsFactors = FALSE)
for (k in c("CM", "EC")) { y <- cx[cx$ct == k, ]
  w(k, ": ", length(unique(y$pde)), " PDEs x ", length(unique(y$mech)), " list genes = ", nrow(y), " pairs; FDR<0.05: ", sum(y$FDR < 0.05), " (", sum(y$FDR < 0.05 & y$rho > 0), " positive, ", sum(y$FDR < 0.05 & y$rho < 0), " negative)")
  w("  PDEs tested: ", paste(unique(y$pde), collapse = ", "))
  for (p in grep("^PDE4", unique(y$pde), value = TRUE)) { z <- y[y$pde == p & y$FDR < 0.05, ]; z <- z[order(z$FDR), ]
    w("  ", p, ": ", nrow(z), " significant partners: ", if (nrow(z)) paste(sprintf("%s rho %s FDR %s", z$mech, s3(z$rho), s3(z$FDR)), collapse = "; ") else "none") } }
rb <- read.csv("coexpression_broad/PDE4_x_mech_summary.csv", stringsAsFactors = FALSE)
rb <- rb[rb$mech %in% MECH & rb$robust, ]
w("Robust (script-30 criterion) PDE4 x list-gene pairs among the final 44 genes: ", nrow(rb), " -> ", paste(sprintf("%s %s-%s rho %s", rb$cell_type, rb$pde, rb$mech, s3(rb$rho.adjusted)), collapse = "; "))
as <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_association.csv", stringsAsFactors = FALSE)
w("PDE4A-FLNA association (log2 CPM, pseudobulk), per cell type x subset:")
for (i in seq_len(nrow(as))) with(as[i, ], w(sprintf("  %s %-5s | LMM slope %s +/- %s, LRT p %s (%d donors, %d samples) | rmcorr r %s p %s (%d donors, %d samples; region-adjusted r %s p %s) | between-donor rho %s p %s | LV-only rho_adj %s p %s (n %d) | RV-only rho_adj %s p %s (n %d)",
  cell_type, subset, s3(LMM_slope), s3(LMM_SE), s3(LMM_p), LMM_n_donors, LMM_n, s3(rmcorr_r), s3(rmcorr_p), rmcorr_n_donors, rmcorr_n, s3(rmcorr_regionadj_r), s3(rmcorr_regionadj_p),
  s3(between_donor_rho), s3(between_donor_p), s3(LV_only_rho_adj), s3(LV_only_p), LV_only_n, s3(RV_only_rho_adj), s3(RV_only_p), RV_only_n)))
w("  LMM: FLNA ~ PDE4A + region + sex + (1 | donor), REML = FALSE; p = LRT vs model without PDE4A. 'all' adds disease as covariate.")
w("  rmcorr: within-donor association across LV/RV (donors with both regions). LV-only / RV-only: Spearman of residuals after disease + sex (per region).")
for (k in c("CM", "EC")) { pc <- read.csv(file.path("pde4a_flna_2026Dec", paste0(k, "_per_sample_logCPM.csv")), stringsAsFactors = FALSE)
  pc <- pc[pc$disease2 %in% c("donor", "DCM"), ]; pc$disease2 <- factor(pc$disease2, c("donor", "DCM"))
  m1 <- lmer(FLNA ~ PDE4A * disease2 + region + sex + (1 | donor_id), pc, REML = FALSE); m0 <- update(m1, . ~ . - PDE4A:disease2)
  w(sprintf("  %s PDE4A x disease interaction (LMM LRT, added in this facts script): interaction estimate %s, p %s (n %d samples, %d donors)", k, s3(fixef(m1)["PDE4A:disease2DCM"]), s3(anova(m0, m1)$`Pr(>Chisq)`[2]), nrow(pc), length(unique(pc$donor_id)))) }
rt <- read.csv("pde4a_flna_2026Dec/PDE4A_FLNA_ratio_tests.csv", stringsAsFactors = FALSE)
w("PDE4A/FLNA ratio (log2(PDE4A/FLNA) from log2 CPM), DCM vs donor:")
for (i in seq_len(nrow(rt))) with(rt[i, ], w(sprintf("  %s %s: donor n %d mean %s; DCM n %d mean %s; delta %s (SE %s), lm+sex p %s; Wilcoxon p %s; bootstrap 95%% CI %s to %s; quasibinomial log2OR %s p %s",
  cell_type, region, n_donor, s3(mean_ratio_donor), n_DCM, s3(mean_ratio_DCM), s3(delta_log2), s3(lm_SE), s3(lm_p), s3(wilcox_p), s3(boot_delta_CI_low), s3(boot_delta_CI_high), s3(quasibinom_log2OR), s3(quasibinom_p))))
el <- read.csv("pde4a_flna_2026Dec/edgeR_logFC_PDE4A_FLNA.csv", stringsAsFactors = FALSE)
w("edgeR PDE4A / FLNA per contrast:"); for (i in seq_len(nrow(el))) with(el[i, ], w(sprintf("  %s: PDE4A %s (FDR %s); FLNA %s (FDR %s)", contrast, s3(PDE4A_logFC), s3(PDE4A_FDR), s3(FLNA_logFC), s3(FLNA_FDR))))

# ---------------- 3h Fig10 ----------------
H("3h. FIG10: ENRICHMENT (CM LV DCM vs donor)")
w("clusterProfiler enrichGO (BP, CC, MF; org.Hs.eg.db; pvalueCutoff 0.05, qvalueCutoff 0.2, then kept p.adjust < 0.05) and enrichKEGG (organism hsa, online KEGG REST);")
w("input: FDR < 0.05 & log2FC >= 1 (up) / <= -1 (down), Ensembl -> Entrez (mapIds, first match); universe = all genes tested in edgeR with an Entrez ID; up and down tested separately.")
d <- de("CM_LV_DCM_vs_donor"); w("Input sizes (gene rows): up ", sum(d$FDR < 0.05 & d$logFC >= 1), ", down ", sum(d$FDR < 0.05 & d$logFC <= -1), " (213 / 336 mapped Entrez IDs as logged by the script)")
E <- read.csv(file.path(V1, "Table_enrichment_CM_LV_DCM_vs_donor.csv"), stringsAsFactors = FALSE)
w("Significant terms per source x direction: ", paste(names(table(paste(E$source, E$direction))), table(paste(E$source, E$direction)), sep = " = ", collapse = "; "))
for (k in split(E, paste(E$source, E$direction))) { k <- k[order(k$p.adjust), ][1:min(6, nrow(k)), ]
  w("  ", k$source[1], " ", k$direction[1], ": ", paste(sprintf("%s (p.adj %s, %d genes)", k$Description, s3(k$p.adjust), k$Count), collapse = "; ")) }
w("ECM / adhesion / cytoskeleton / sarcomere / cAMP terms (highlight regex) with genes:")
hh <- E[E$highlight, ]; hh <- hh[order(hh$p.adjust), ]
for (i in seq_len(nrow(hh))) w(sprintf("  %s %s | %s | p.adj %s | %d genes: %s", hh$source[i], hh$direction[i], hh$Description[i], s3(hh$p.adjust[i]), hh$Count[i], gsub("/", ", ", hh$geneID[i])))
w("Highlight regex: mechan|cytoskelet|actin (word)|extracellular matrix|collagen|focal adhesion|integrin|cell-substrate|adhesion|sarcomer|Z disc|myofibril|cAMP|adrenergic|muscle contraction|stress fiber|basement membrane")
E0 <- read.csv(file.path(V1, "Table_enrichment_CM_LV_DCM_vs_donor_lfc0.csv"), stringsAsFactors = FALSE)
w("Sensitivity (no logFC threshold; 2402 up / 3096 down; not in thesis figures): top terms:")
for (k in split(E0, paste(E0$source, E0$direction))) { k <- k[order(k$p.adjust), ][1:min(3, nrow(k)), ]; w("  ", k$source[1], " ", k$direction[1], ": ", paste(sprintf("%s (%s)", k$Description, s3(k$p.adjust)), collapse = "; ")) }

# ---------------- 3i Fig11 ----------------
H("3i. FIG11: STRING")
ann <- read.csv(file.path(V1, "Table_STRING_input_nodes.csv"), stringsAsFactors = FALSE)
w("PDE4-only version: ", nrow(ann), " input nodes. Selection: PDE4A, PDE4B, PDE4D + list genes co-expressed with any PDE4 isoform in CM (Fig9a FDR < 0.05) + list genes DE in CM LV DCM vs donor (FDR < 0.05) (IP-MS is no longer a source in this rerun).")
for (cl in c("coexpressed_with_PDE4", "DE_CM_LV", "IPMS", "both_transcriptomics_and_IPMS")) w("  ", cl, " (", sum(ann[[cl]] & !ann$PDE4), "): ", paste(ann$gene[ann[[cl]] & !ann$PDE4], collapse = ", "))
e1 <- read.csv(file.path(V1, "Table_STRING_edges_score400.csv"), stringsAsFactors = FALSE)
k1 <- unique(apply(e1[, c("preferredName_A", "preferredName_B")], 1, function(x) paste(sort(x), collapse = "|")))
w("  Edges (score >= 0.4, unique pairs): ", length(k1), "; nodes with >= 1 edge: ", length(unique(unlist(strsplit(k1, "\\|")))), " of ", nrow(ann))
ev <- read.csv(file.path(V2, "data", "Fig11_edge_evidence.csv"), stringsAsFactors = FALSE); w("  Edge evidence classes: ", paste(names(table(ev$evidence)), table(ev$evidence), sep = " = ", collapse = "; "))
e2 <- read.csv(file.path(V2, "Table_STRING_edges_allPDE_score400.csv"), stringsAsFactors = FALSE)
k2 <- unique(apply(e2[, c("preferredName_A", "preferredName_B")], 1, function(x) paste(sort(x), collapse = "|")))
w("All-PDE version: ", 15 + sum(!ann$PDE4), " input nodes (15 PDEs + same ", sum(!ann$PDE4), " candidates); unique edges ", length(k2))
pc2 <- read.csv(file.path(V2, "data", "Fig11_allPDE_PDE_candidate_edges.csv"), stringsAsFactors = FALSE)
w("  PDE-candidate edges (", nrow(pc2), "): channel scores escore = experiments, dscore = curated databases, tscore = text mining, ascore = co-expression")
for (i in seq_len(nrow(pc2))) with(pc2[i, ], w(sprintf("    %s-%s combined %s | experiments %s, databases %s, textmining %s, coexpression %s | class: %s", A, B, s3(score), s3(escore), s3(dscore), s3(tscore), s3(ascore), evidence)))
w("  PDE4-only version PDE edges: ", paste(k1[grepl("PDE", k1)], collapse = "; "))

# ---------------- 3j mech list ----------------
H("3j. MECHANOSENSITIVE LIST CONSTRUCTION (script 41 + manual edits)")
w(paste(readLines("mech_list_2026Dec/mech_candidates_summary.txt", encoding = "UTF-8"), collapse = "\n"))
full <- read.csv("mech_list_2026Dec/mech_candidates_full.csv", stringsAsFactors = FALSE)
w(""); w("Rule definitions: sources = GeneSet_core (GO BP response to mechanical stimulus, GO BP response to muscle stretch, GO MF mechanosensitive monoatomic ion channel activity),")
w("  GeneSet_struct (GO BP cardiac muscle cell contraction, focal adhesion assembly, sarcomere organization; KEGG cardiac muscle contraction, focal adhesion, regulation of actin cytoskeleton; Reactome integrin signalling),")
w("  Literature (previous 50-gene curated thesis list). IP-MS is NOT a source in this rerun. cAMP/adrenergic sets were annotation only (not counted).")
w("  Expression filter: mean CPM >= 1 in CM or EC region-split pseudobulk (donor + DCM). Significance: FDR < 0.05 in >= 1 broad DCM-vs-donor or genotype contrast (CM or EC, LV or RV).")
w("  Strict rule = expressed AND >= 2 sources AND significant in >= 1 contrast: ", sum(full$proposed_main_strict), " genes")
w("  Strict genes: ", paste(sort(full$gene[full$proposed_main_strict]), collapse = ", "))
w("  Final list (44) = strict 47 minus BAD, MAPK8, PIK3CA, JUN, MAPK3, FGF2, GATA4 (generic signalling / transcription factors, not mechanosensors) plus literature-only significant DCM genes LMNA, FHL2, DES, NEXN (manual retain): 47 - 7 + 4 = 44.")
w("  Final list by category: ", paste(names(table(ML$category)), table(ML$category), sep = " = ", collapse = "; "))
for (cg in unique(ML$category)) w("    ", cg, ": ", paste(ML$gene[ML$category == cg], collapse = ", "))

# ---------------- 3k PDE4A per patient ----------------
H("3k. PDE4A PER-PATIENT / DETECTION (CM)")
ds <- read.csv("pde4a_detection_2026Dec/CM_detection_summary.csv", stringsAsFactors = FALSE)
for (i in seq_len(nrow(ds))) with(ds[i, ], w(sprintf("  %s %s %s (n %d): %% nuclei median %s (range %s-%s), CPM median %s (range %s-%s), observed/Poisson-expected median %s; Wilcoxon DCM vs donor p(%%) %s, p(CPM) %s",
  gene, region, group, n_samples, s3(pct_median), s3(pct_min), s3(pct_max), s3(CPM_median), s3(CPM_min), s3(CPM_max), s3(obs_over_expected_median), s3(wilcoxon_p_pct_DCM_vs_donor), s3(wilcoxon_p_CPM_DCM_vs_donor))))
ps <- read.csv("pde4a_detection_2026Dec/CM_per_sample_detection.csv", stringsAsFactors = FALSE)
for (rg in c("LV", "RV")) { don <- ps[ps$region == rg & ps$group == "donor", ]; dcm <- ps[ps$region == rg & ps$group == "DCM", ]
  w(sprintf("  %s: DCM samples with PDE4A CPM below the lowest donor (%s CPM): %d of %d; below donor median: %d of %d", rg, s3(min(don$PDE4A_CPM)), sum(dcm$PDE4A_CPM < min(don$PDE4A_CPM)), nrow(dcm), sum(dcm$PDE4A_CPM < median(don$PDE4A_CPM)), nrow(dcm))) }
oe <- read.csv("pde4a_detection_2026Dec/CM_LV_observed_vs_poisson_expected.csv", stringsAsFactors = FALSE)
w("  CM LV observed vs Poisson-expected detection (expected % = 1 - exp(-p x UMI) per nucleus, p = pseudobulk fraction; i.e. if every nucleus expressed the gene at the same level):")
for (i in seq_len(nrow(oe))) with(oe[i, ], w(sprintf("    %s %s: observed %s%%, expected %s%%, ratio %s, CPM median %s", gene, group, s3(pct_observed), s3(pct_expected_if_uniform), s3(obs_over_exp), s3(CPM_median))))
w("  Interpretation used before: ~5-6% PDE4A detection in CM is what sampling depth predicts for a uniformly expressed low-abundance transcript (ratio ~0.95), so it does not imply only 5% of cardiomyocytes express PDE4A.")
close(con); message("written ", OUTF)
