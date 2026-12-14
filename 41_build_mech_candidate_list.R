# Reproducible mechanosensitive candidate list (for review before any figure is redrawn).
# Run from CM_EC/region_fixed_2026Dec.  Output: mech_list_2026Dec/
#
# Sources (each gene tagged with every source):
#   GeneSet_core   : GO response to mechanical stimulus, GO response to muscle stretch,
#                    GO mechanosensitive monoatomic ion channel activity
#   GeneSet_struct : GO focal adhesion assembly, GO sarcomere organization, GO cardiac muscle cell
#                    contraction, KEGG focal adhesion, KEGG cardiac muscle contraction,
#                    KEGG regulation of actin cytoskeleton, Reactome integrin signalling
#   Literature     : ../Mechanosensitive_Protein_list_updated.xlsx (with its Type column)
#   IP-MS          : pan-PDE4D IP-MS, Glasgow Polyomics 2356 ("selected" sheet), proteins in any IP
#                    lane and in no mock lane (56 gene names)
#   cAMP context   : GO adrenergic receptor signalling, KEGG EP/NE-ADRB-cAMP, Reactome adrenoceptors
#                    (annotation only, NOT counted as mechanosensitive)
#   ClinGen DCM    : high-evidence DCM genes (Definitive/Strong/Moderate) from the updated ClinGen
#                    DCM gene curation paper in Thesis/papers (annotation only)
# Expression (region-split pseudobulk, LV = broad, donor + DCM samples): mean CPM per cell type,
# and % of nuclei with >= 1 UMI (mean over samples).

suppressPackageStartupMessages({ library(Matrix); library(edgeR) })
source("00_utils_edger.R"); source("10_region_utils.R")
OUT <- "mech_list_2026Dec"; dir.create(OUT, showWarnings = FALSE)
GMT_DIR <- file.path("..", "..", "All_Celltype", "refgmt")
read_gmt <- function(f) { l <- strsplit(readLines(f, warn = FALSE), "\t")[[1]]; list(name = l[1], genes = unique(l[-(1:2)])) }
gmts <- lapply(setdiff(list.files(GMT_DIR, pattern = "\\.gmt$", full.names = TRUE),
                       list.files(GMT_DIR, pattern = "^c2\\.all", full.names = TRUE)), read_gmt)
names(gmts) <- sapply(gmts, `[[`, "name")
CORE <- c("GOBP_RESPONSE_TO_MECHANICAL_STIMULUS", "GOBP_RESPONSE_TO_MUSCLE_STRETCH", "GOMF_MECHANOSENSITIVE_MONOATOMIC_ION_CHANNEL_ACTIVITY")
CAMP <- grep("ADRENERGIC|ADRB|ADRENOCEPTORS", names(gmts), value = TRUE)
STRUCT <- setdiff(names(gmts), c(CORE, CAMP))

lit <- readxl::read_excel(file.path("..", "Mechanosensitive_Protein_list_updated.xlsx"))
lit <- data.frame(gene = toupper(trimws(lit[["Gene Name"]])), type = trimws(gsub(" ", " ", lit[["Type"]])), stringsAsFactors = FALSE)
lit <- lit[!is.na(lit$gene) & lit$gene != "" & !duplicated(lit$gene), ]

IPMS <- c("A2M","AEBP1","ANK1","ANK3","ATP1A1","ATP2A2","BARD1","BTBD10","C3","CAPN1","CCDC30","CP","DCST1",
          "DYNC1I2","DYSF","EEF1A1P5","EHBP1","FAM13C","FAM184B","FLNA","FLNC","FN1","GPATCH8","GPR22","GRK2",
          "GTF3C1","HDAC11","HDAC5","HPX","IQCF2","ITGAL","LETM1","MAST2","MMP9","PLK4","PNMA8A","RASGRP3","RHAG",
          "RHD","SDR39U1","SEMA4B","SLC25A3","SLC25A4","SLC2A1","SLC35G1","SLC4A1","SMARCA2","SPG11","SRP72","SYK",
          "THBS1","TLN1","TSSK1B","TTN","UACA","ZBED8")
CLINGEN <- c(ACTN2="Definitive", BAG3="Definitive", DES="Definitive", DSP="Definitive", FLNC="Definitive", LMNA="Definitive",
             LMOD2="Definitive", MYH7="Definitive", `NKX2-5`="Definitive", PLN="Definitive", PPP1R13L="Definitive",
             RBM20="Definitive", SCN5A="Definitive", TNNC1="Definitive", TNNT2="Definitive", TTN="Definitive",
             JPH2="Strong", LDB3="Strong", NEXN="Strong", NRAP="Strong", PPA2="Strong", PRDM16="Strong", TBX20="Strong",
             TNNI3="Strong", VCL="Strong", ACTC1="Moderate", BAG5="Moderate", FLII="Moderate", MYLK3="Moderate",
             MYZAP="Moderate", PLEKHM2="Moderate", RPL3L="Moderate", TNNI3K="Moderate", TPM1="Moderate")

genes <- sort(unique(c(unlist(lapply(gmts[c(CORE, STRUCT)], `[[`, "genes")), lit$gene, IPMS)))
setnames <- function(g, S) vapply(g, function(x) paste(sub("\\.v2025.*", "", S[sapply(S, function(s) x %in% gmts[[s]]$genes)]), collapse = ";"), "")
tab <- data.frame(gene = genes, stringsAsFactors = FALSE)
tab$core_sets <- setnames(genes, CORE); tab$struct_sets <- setnames(genes, STRUCT)
tab$in_GeneSet_core <- tab$core_sets != ""; tab$in_GeneSet_struct <- tab$struct_sets != ""
tab$in_Literature <- genes %in% lit$gene; tab$literature_type <- lit$type[match(genes, lit$gene)]
tab$in_IPMS <- genes %in% IPMS
tab$cAMP_context <- setnames(genes, CAMP)
tab$ClinGen_DCM <- unname(CLINGEN[genes])
tab$n_sources <- tab$in_GeneSet_core + tab$in_GeneSet_struct + tab$in_Literature + tab$in_IPMS
tab$sources <- apply(tab[, c("in_GeneSet_core", "in_GeneSet_struct", "in_Literature", "in_IPMS")], 1,
                     function(r) paste(c("GeneSet_core", "GeneSet_struct", "Literature", "IP-MS")[r], collapse = "+"))

# ---- expression (region-split, broad LV, donor + DCM samples) ----
sym_of <- function(ens) add_symbol_from_ensembl(data.frame(ensembl = ens))$symbol
for (ct in c("CM", "EC")) {
  tpb <- read_tissue_pb(ct, "pseudobulk_by_tissue")
  det <- Matrix::readMM(file.path("pseudobulk_by_tissue", paste0(ct, "_tissue.detected.mtx")))
  dimnames(det) <- dimnames(tpb$counts)
  pb <- collapse_region(tpb, "broad", 100)
  dpb <- collapse_region(list(counts = methods::as(det, "CsparseMatrix"), meta = tpb$meta), "broad", 100)
  k <- pb$meta$disease2 %in% c("donor", "DCM")
  cp <- cpm(DGEList(as.matrix(pb$counts[, k])))
  fr <- sweep(as.matrix(dpb$counts[, k]), 2, dpb$meta$n_cells[k], "/")
  # gene names from the export (feature_name column), fall back to org.Hs.eg.db
  gtab <- read.delim(file.path("pseudobulk_by_tissue", paste0(ct, "_tissue.genes.tsv")), header = FALSE, stringsAsFactors = FALSE)
  s <- gtab$V2[match(rownames(cp), gtab$V1)]
  i <- match(tab$gene, s)
  tab[[paste0(ct, "_meanCPM")]] <- round(rowMeans(cp)[i], 2)
  tab[[paste0(ct, "_pct_nuclei")]] <- round(100 * rowMeans(fr)[i], 2)
}
tab$passes_filter <- (!is.na(tab$CM_meanCPM) & tab$CM_meanCPM >= 1) | (!is.na(tab$EC_meanCPM) & tab$EC_meanCPM >= 1)

# ---- DE from results_broad ----
R <- "results_broad"
getde <- function(f) { if (!file.exists(file.path(R, f))) return(NULL); d <- read.csv(file.path(R, f)); d[!is.na(d$symbol) & !duplicated(d$symbol), ] }
for (nm in c("CM_LV_DCM_vs_donor", "EC_LV_DCM_vs_donor")) {
  d <- getde(paste0(nm, "_edgeR_all.csv")); i <- match(tab$gene, d$symbol)
  tab[[paste0(nm, "_logFC")]] <- signif(d$logFC[i], 3); tab[[paste0(nm, "_FDR")]] <- signif(d$FDR[i], 3)
}
conts <- sub("_edgeR_all.csv$", "", list.files(R, pattern = "_(DCM_vs_donor|vs_donor|vs_PVneg)_edgeR_all.csv$"))
sigs <- sapply(conts, function(nm) { d <- getde(paste0(nm, "_edgeR_all.csv")); tab$gene %in% d$symbol[d$FDR < 0.05] })
tab$n_sig_broad_contrasts <- rowSums(sigs)
tab$sig_contrasts <- apply(sigs, 1, function(r) paste(conts[r], collapse = ";"))

# ---- functional category ----
cat_of <- function(g, lt, core, st) {
  if (!is.na(lt)) {
    return(switch(lt, "Z-disc" = , "Sarcomere" = "Sarcomere/Z-disc", "Cytoskeleton" = , "Microtubules" = "Cytoskeleton",
                  "Extracellular matrix" = "ECM/integrin", "Intercalated disc" = "Intercalated disc/sarcolemma",
                  "Sarcolemma" = "Intercalated disc/sarcolemma", "Ion Channel" = "Ion channel",
                  "Nucleus" = "Nucleus/LINC", "Sarcoplasmic reticulum" = "SR/Ca handling", "Other"))
  }
  if (grepl("MECHANOSENSITIVE_MONOATOMIC", core) || grepl("^(KCN|SCN|CACN|TRP|PIEZO|ASIC|HCN|CLCN|TMEM63|TMC)", g)) return("Ion channel")
  if (grepl("^(LMN|SYNE|SUN[12]$|EMD$|TMPO)", g)) return("Nucleus/LINC")
  if (grepl("^(COL|LAM|FN1$|THBS|TNC$|TNX|MMP|SPP1|VTN|FBN|ELN$|POSTN)", g)) return("ECM/integrin")
  if (grepl("^ITG", g) || grepl("FOCAL_ADHESION|INTEGRIN", st)) return("Focal adhesion/integrin")
  if (grepl("SARCOMERE|CARDIAC_MUSCLE", st)) return("Sarcomere/Z-disc")
  if (grepl("ACTIN_CYTOSKELETON", st)) return("Cytoskeleton")
  "Other"
}
tab$category <- mapply(cat_of, tab$gene, tab$literature_type, tab$core_sets, tab$struct_sets)

tab$proposed_main <- tab$passes_filter & (tab$n_sources >= 2 | tab$n_sig_broad_contrasts > 0)
# strict version (recommended for the main figure): expressed AND >= 2 independent sources AND significant in >= 1 broad contrast
tab$proposed_main_strict <- tab$passes_filter & tab$n_sources >= 2 & tab$n_sig_broad_contrasts > 0
# tighter tier: direct mechanosensing evidence (core GO set or literature or IP-MS), expressed, and DE in LV DCM vs donor
tab$tier1_core <- tab$passes_filter & (tab$in_GeneSet_core | tab$in_Literature | tab$in_IPMS) &
  ((!is.na(tab$CM_LV_DCM_vs_donor_FDR) & tab$CM_LV_DCM_vs_donor_FDR < 0.05) | (!is.na(tab$EC_LV_DCM_vs_donor_FDR) & tab$EC_LV_DCM_vs_donor_FDR < 0.05))
tab <- tab[order(-tab$tier1_core, -tab$n_sources, tab$category, tab$gene), ]
write.csv(tab, file.path(OUT, "mech_candidates_full.csv"), row.names = FALSE, na = "")

# ---- summary ----
sink(file.path(OUT, "mech_candidates_summary.txt"))
cat("Gene sets used:\n"); for (s in names(gmts)) cat(sprintf("  %-70s %4d genes  [%s]\n", s, length(gmts[[s]]$genes),
  ifelse(s %in% CORE, "core", ifelse(s %in% CAMP, "cAMP context (not counted)", "structural"))))
cat("\nGenes per source (union of non-cAMP sources =", nrow(tab), "):\n")
print(colSums(tab[, c("in_GeneSet_core", "in_GeneSet_struct", "in_Literature", "in_IPMS")]))
cat("\nSource combinations (Venn counts):\n"); print(sort(table(tab$sources), decreasing = TRUE))
cat("\nPasses expression filter (mean CPM >= 1 in CM or EC):", sum(tab$passes_filter), "\n")
print(table(source = tab$sources, passes = tab$passes_filter))
l <- tab[tab$in_Literature, ]
cat("\nCurrent literature list (", nrow(l), "): pass", sum(l$passes_filter), "; fail:", paste(l$gene[!l$passes_filter], collapse = ", "), "\n")
cat("Literature genes also in a GO/KEGG/Reactome set:", sum(l$in_GeneSet_core | l$in_GeneSet_struct),
    "; only literature:", paste(l$gene[!(l$in_GeneSet_core | l$in_GeneSet_struct) & !l$in_IPMS], collapse = ", "), "\n")
ip <- tab[tab$in_IPMS, ]
cat("\nIP-MS genes (", nrow(ip), "): pass", sum(ip$passes_filter), "; in a gene set or literature:",
    paste(ip$gene[ip$n_sources >= 2], collapse = ", "), "\n")
cat("\nproposed_main (passes AND (>=2 sources OR sig in any broad DCM/genotype contrast)):", sum(tab$proposed_main), "\n")
print(table(tab$category[tab$proposed_main]))
cat("
proposed_main_strict (passes AND >=2 sources AND sig in >=1 broad contrast):", sum(tab$proposed_main_strict), "
")
ps <- tab[tab$proposed_main_strict, ]
for (cg in sort(unique(ps$category))) cat(sprintf("  %-30s %s
", cg, paste(ps$gene[ps$category == cg], collapse = ", ")))
cat("\ntier1_core (expressed AND (core GO or literature or IP-MS) AND FDR<0.05 in CM or EC LV DCM vs donor):", sum(tab$tier1_core), "\n")
t1 <- tab[tab$tier1_core, ]
for (cg in sort(unique(t1$category))) cat(sprintf("  %-30s %s\n", cg, paste(t1$gene[t1$category == cg], collapse = ", ")))
cat("\nClinGen DCM high-evidence genes and their status:\n")
cg <- tab[!is.na(tab$ClinGen_DCM), c("gene", "ClinGen_DCM", "sources", "passes_filter", "tier1_core")]
print(cg, row.names = FALSE)
cat("ClinGen genes not in any mechanosensitive source:", paste(setdiff(names(CLINGEN), tab$gene), collapse = ", "), "\n")
sink()
message("Done")
