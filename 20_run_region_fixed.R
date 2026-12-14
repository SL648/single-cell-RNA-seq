# Rerun of the CM/EC region analyses on correctly region-split pseudobulk.
#
# Run from this folder (CM_EC/region_fixed_2026Dec):
#   Rscript 20_run_region_fixed.R broad      # LV = LV free wall + septum + apex (default)
#   Rscript 20_run_region_fixed.R freewall   # LV = LV free wall only
#
# Inputs : pseudobulk_by_tissue/{CM,EC}_tissue.*  (from 01_build_pseudobulk_by_tissue.py)
#          ../Mechanosensitive_Protein_list_updated.xlsx
#          old results in ..  (only for the old-vs-new comparison table)
# Outputs: results_<lv_def>/  (old files in CM_EC/ are not touched)

args <- commandArgs(trailingOnly = TRUE)
LV_DEF <- if (length(args) >= 1) args[1] else "broad"
stopifnot(LV_DEF %in% c("broad", "freewall"))
PB_DIR <- "pseudobulk_by_tissue"
OLD_DIR <- ".."
MECH_XLSX <- file.path("..", "Mechanosensitive_Protein_list_updated.xlsx")
MIN_CELLS <- 100
OUT <- paste0("results_", LV_DEF)
dir.create(OUT, showWarnings = FALSE)

source("00_utils_edger.R")
source("00_gene_lists.R")
source("10_region_utils.R")

KEY_GENES <- c("PDE4A", "PDE4B", "PDE4D", "PDE3A", "PDE3B", "PDE2A", "PDE5A", "PDE1A",
               "FLNA", "FLNC", "TTN", "LMNA", "VCL", "TLN2", "FHL2")
o <- function(...) file.path(OUT, paste0(...))
all_res <- list()   # name -> deg, for the old-vs-new table
n_log <- list()

keep_res <- function(name, res, title) {
  if (is.null(res)) return(invisible(NULL))
  write.csv(res$deg, o(name, "_edgeR_all.csv"), row.names = FALSE)
  p <- make_volcano(res$deg, title = title, pde_genes = PDE_GENES, mech_genes = MECH_GENES)
  save_plot_png(o(name, "_volcano.png"), p, 7, 5)
  all_res[[name]] <<- res$deg
  invisible(NULL)
}

sample_table <- list()
for (ct in CELLTYPES) {
  tpb <- read_tissue_pb(ct, PB_DIR)
  pb <- collapse_region(tpb, LV_DEF, MIN_CELLS)
  write.csv(pb$meta, o(ct, "_region_pseudobulk_meta.csv"))
  sample_table[[ct]] <- data.frame(cell_type = ct, as.data.frame(table(region = pb$meta$region,
                                            group = ifelse(is.na(pb$meta$disease2), pb$meta$disease, pb$meta$disease2))))
  lab <- if (LV_DEF == "broad") "LV" else "LV free wall"

  # 1) paired LV vs RV within donors / within DCM
  r <- run_paired_lv_rv(pb, pb$meta$disease2 %in% "donor")
  keep_res(paste0(ct, "_donor_LV_vs_RV"), r, paste0(ct, ": donor ", lab, " vs RV (paired, n=", r$n_pairs, ")"))
  if (!is.null(r)) n_log[[paste0(ct, "_donor_LV_vs_RV")]] <- paste0("pairs=", r$n_pairs)
  r <- run_paired_lv_rv(pb, pb$meta$disease2 %in% "DCM")
  keep_res(paste0(ct, "_DCM_LV_vs_RV"), r, paste0(ct, ": DCM ", lab, " vs RV (paired, n=", r$n_pairs, ")"))
  if (!is.null(r)) n_log[[paste0(ct, "_DCM_LV_vs_RV")]] <- paste0("pairs=", r$n_pairs)

  # 2) DCM vs donor within each region (~ disease2 + sex)
  for (rg in c("LV", "RV")) {
    keep <- pb$meta$region == rg & pb$meta$disease2 %in% c("donor", "DCM")
    r <- run_two_group_contrast(pb, keep, "disease2", c("donor", "DCM"), "disease2DCM")
    nm <- paste0(ct, "_", rg, "_DCM_vs_donor")
    keep_res(nm, r, paste0(ct, ": ", ifelse(rg == "LV", lab, rg), " DCM vs donor"))
    if (!is.null(r)) n_log[[nm]] <- paste(names(table(r$meta$disease2)), table(r$meta$disease2), sep = "=", collapse = " ")
  }

  # 3) genotype vs donor and vs PVneg, per region -> heatmaps
  for (rg in c("LV", "RV")) {
    donor_results <- list(); pv_results <- list()
    for (g in GENOTYPE_GROUPS) {
      keep <- pb$meta$region == rg & (pb$meta$disease == "normal" |
        (pb$meta$disease == "dilated cardiomyopathy" & pb$meta$Primary.Genetic.Diagnosis %in% g))
      pb2 <- subset_pb(pb, keep)
      pb2$meta$geno2 <- ifelse(pb2$meta$disease == "normal", "donor", g)
      r <- run_two_group_contrast(pb2, rep(TRUE, nrow(pb2$meta)), "geno2", c("donor", g), paste0("geno2", g))
      donor_results[g] <- list(r)
      nm <- paste0(ct, "_", rg, "_", g, "_vs_donor")
      if (!is.null(r)) {
        write.csv(r$deg, o(nm, "_edgeR_all.csv"), row.names = FALSE)
        all_res[[nm]] <- r$deg
        n_log[[nm]] <- paste(names(table(r$meta$geno2)), table(r$meta$geno2), sep = "=", collapse = " ")
        if (rg == "LV") save_plot_png(o(nm, "_volcano.png"),
          make_volcano(r$deg, paste0(ct, ": ", lab, " ", g, " vs donor"), pde_genes = PDE_GENES, mech_genes = MECH_GENES), 7, 5)
      }
    }
    for (g in setdiff(GENOTYPE_GROUPS, "PVneg")) {
      keep <- pb$meta$region == rg & pb$meta$disease == "dilated cardiomyopathy" &
        pb$meta$Primary.Genetic.Diagnosis %in% c("PVneg", g)
      pb2 <- subset_pb(pb, keep)
      pb2$meta$geno2 <- factor(pb2$meta$Primary.Genetic.Diagnosis, levels = c("PVneg", g))
      r <- run_two_group_contrast(pb2, rep(TRUE, nrow(pb2$meta)), "geno2", c("PVneg", g), paste0("geno2", g))
      pv_results[g] <- list(r)
      nm <- paste0(ct, "_", rg, "_", g, "_vs_PVneg")
      if (!is.null(r)) {
        write.csv(r$deg, o(nm, "_edgeR_all.csv"), row.names = FALSE)
        all_res[[nm]] <- r$deg
        n_log[[nm]] <- paste(names(table(r$meta$geno2)), table(r$meta$geno2), sep = "=", collapse = " ")
      }
    }
    cell_label <- ifelse(ct == "CM", "Cardiomyocytes", "Endothelial cells")
    rglab <- ifelse(rg == "LV", lab, rg)
    for (spec in list(list(res = donor_results, ord = GENOTYPE_GROUPS, suf = "genotype_vs_donor"),
                      list(res = pv_results, ord = setdiff(GENOTYPE_GROUPS, "PVneg"), suf = "genotype_vs_PVneg"))) {
      pde_df <- build_heatmap_df(spec$res, PDE_GENES, spec$ord)
      if (nrow(pde_df) > 0) {
        write.csv(pde_df, o(ct, "_", rg, "_heatmap_PDE_", spec$suf, ".csv"), row.names = FALSE)
        save_plot_png(o(ct, "_", rg, "_heatmap_PDE_", spec$suf, ".png"),
                      plot_heatmap_tile(pde_df, paste0(cell_label, " ", rglab, ": PDE (", spec$suf, ")")), 6.5, 6.5)
      }
      mech_df <- build_heatmap_df(spec$res, MECH_GENES_ORDERED, spec$ord)
      if (nrow(mech_df) > 0) {
        write.csv(mech_df, o(ct, "_", rg, "_heatmap_mechanosensitive_", spec$suf, ".csv"), row.names = FALSE)
        save_plot_png(o(ct, "_", rg, "_heatmap_mechanosensitive_", spec$suf, ".png"),
                      plot_heatmap_tile(mech_df, paste0(cell_label, " ", rglab, ": mechanosensitive (", spec$suf, ")")) +
                        theme(axis.text.y = element_text(size = 6)), 7, 12)
      }
    }
  }

  # 4) per-sample logCPM of key genes, for replacing the PDE4A/FLNA LV expression plots
  y <- DGEList(as.matrix(pb$counts)); y <- calcNormFactors(y)
  lc <- cpm(y, log = TRUE, prior.count = 1)
  sym <- add_symbol_from_ensembl(data.frame(ensembl = rownames(lc)))$symbol
  idx <- which(sym %in% KEY_GENES)
  if (length(idx) == 0) { message("no key genes found for ", ct); next }
  long <- do.call(rbind, lapply(idx, function(i) data.frame(
    sample = colnames(lc), symbol = sym[i], logCPM = lc[i, ],
    region = pb$meta$region, group = pb$meta$disease2, genotype = pb$meta$Primary.Genetic.Diagnosis)))
  long <- long[!is.na(long$group), ]
  write.csv(long, o(ct, "_key_genes_logCPM_per_sample.csv"), row.names = FALSE)
  long$group <- factor(long$group, levels = c("donor", "DCM"))
  pl <- long[long$symbol %in% c("PDE4A", "PDE3B", "PDE2A", "FLNA", "FLNC"), ]
  if (nrow(pl) == 0) next
  p <- ggplot(pl,
              aes(x = region, y = logCPM, fill = group)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.7) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.8) +
    facet_wrap(~ symbol, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(donor = "#4DBBD5", DCM = "#E64B35")) +
    theme_classic() + labs(title = paste0(ct, " pseudobulk logCPM (", lab, " / RV, region-split)"), x = NULL)
  save_plot_png(o(ct, "_key_genes_logCPM_boxplot.png"), p, 11, 3.8)
}
write.csv(do.call(rbind, sample_table), o("sample_counts_by_region.csv"), row.names = FALSE)
write.csv(data.frame(contrast = names(n_log), n = unlist(n_log)), o("contrast_sample_sizes.csv"), row.names = FALSE)

# 5) PDE barplot: DCM vs donor, LV and RV
bar <- do.call(rbind, lapply(c("CM", "EC"), function(ct) do.call(rbind, lapply(c("LV", "RV"), function(rg) {
  d <- all_res[[paste0(ct, "_", rg, "_DCM_vs_donor")]]
  if (is.null(d)) return(NULL)
  df <- prep_gene_df(d, PDE_GENES, ifelse(ct == "CM", "Cardiomyocytes", "Endothelial cells"), paste0(rg, "_DCM_vs_donor"))
  df$region <- rg; df
}))))
write.csv(bar, o("Fig_barplot_PDE_LV_RV_DCM_vs_donor.csv"), row.names = FALSE)
save_plot_png(o("Fig_barplot_PDE_LV_RV_DCM_vs_donor.png"),
              plot_bar_disease_by_region(bar, paste0("PDE DE by region (DCM vs donor; LV = ", LV_DEF, ")")), 8, 6)

# 6) old vs new for key + all PDE/mechanosensitive genes
cmp_genes <- unique(c(KEY_GENES, PDE_GENES, MECH_GENES))
cmp <- do.call(rbind, lapply(names(all_res), function(nm) {
  new <- all_res[[nm]]
  oldf <- file.path(OLD_DIR, paste0(nm, "_edgeR_all.csv"))
  old <- if (file.exists(oldf)) read.csv(oldf, stringsAsFactors = FALSE) else NULL
  g <- cmp_genes[cmp_genes %in% new$symbol]
  if (!is.null(old)) g <- union(g, cmp_genes[cmp_genes %in% old$symbol])
  data.frame(contrast = nm, symbol = g,
             new_logFC = new$logFC[match(g, new$symbol)], new_FDR = new$FDR[match(g, new$symbol)],
             old_logFC = if (is.null(old)) NA else old$logFC[match(g, old$symbol)],
             old_FDR = if (is.null(old)) NA else old$FDR[match(g, old$symbol)])
}))
cmp$sig_old <- !is.na(cmp$old_FDR) & cmp$old_FDR < 0.05
cmp$sig_new <- !is.na(cmp$new_FDR) & cmp$new_FDR < 0.05
cmp$changed_call <- cmp$sig_old != cmp$sig_new |
  (cmp$sig_old & cmp$sig_new & sign(cmp$old_logFC) != sign(cmp$new_logFC))
write.csv(cmp, o("old_vs_new_PDE_mech_genes.csv"), row.names = FALSE)
write.csv(cmp[cmp$symbol %in% KEY_GENES, ], o("old_vs_new_KEY_genes.csv"), row.names = FALSE)
nsig <- data.frame(contrast = names(all_res),
  new_FDR05 = sapply(all_res, function(d) sum(d$FDR < 0.05)),
  old_FDR05 = sapply(names(all_res), function(nm) {
    f <- file.path(OLD_DIR, paste0(nm, "_edgeR_all.csv"))
    if (file.exists(f)) sum(read.csv(f)$FDR < 0.05) else NA }))
write.csv(nsig, o("n_DE_genes_old_vs_new.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), o("sessionInfo.txt"))
message("Done: ", OUT)
