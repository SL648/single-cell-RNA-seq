# PDE4A-FLNA association with repeated measures + PDE4A/FLNA ratio (stoichiometry).
# Run from CM_EC/region_fixed_2026Dec. Output: pde4a_flna_2026Dec/
# Data: region-split pseudobulk, LV = broad (Region_x), samples with >= 100 nuclei, donor + DCM.
suppressPackageStartupMessages({ library(Matrix); library(edgeR); library(lme4); library(ggplot2) })
source("00_utils_edger.R"); source("10_region_utils.R")
OUT <- "pde4a_flna_2026Dec"; dir.create(OUT, showWarnings = FALSE)
set.seed(1)
ENS <- c(PDE4A = "ENSG00000065989", FLNA = "ENSG00000196924")

rm_corr <- function(d, adjust_region = FALSE) {
  # rmcorr (Bakdash & Marusich): within-donor association, donors with >= 2 samples
  keep <- d$donor_id %in% names(which(table(d$donor_id) >= 2)); d <- d[keep, ]
  if (length(unique(d$donor_id)) < 3) return(c(n_donors = length(unique(d$donor_id)), n = nrow(d), r_rm = NA, df = NA, p = NA))
  f0 <- if (adjust_region) FLNA ~ factor(donor_id) + region else FLNA ~ factor(donor_id)
  f1 <- update(f0, . ~ . + PDE4A)
  m0 <- lm(f0, d); m1 <- lm(f1, d)
  ss_p <- sum(resid(m0)^2) - sum(resid(m1)^2); ss_e <- sum(resid(m1)^2)
  r <- sign(coef(m1)["PDE4A"]) * sqrt(ss_p / (ss_p + ss_e))
  c(n_donors = length(unique(d$donor_id)), n = nrow(d), r_rm = unname(r), df = m1$df.residual,
    p = anova(m0, m1)[2, "Pr(>F)"])
}
lmm <- function(d, covs) {
  f1 <- as.formula(paste("FLNA ~ PDE4A", if (length(covs)) paste("+", paste(covs, collapse = "+")), "+ (1|donor_id)"))
  m1 <- lmer(f1, d, REML = FALSE); m0 <- update(m1, . ~ . - PDE4A)
  s <- summary(m1)$coefficients["PDE4A", ]
  c(n_donors = length(unique(d$donor_id)), n = nrow(d), slope = unname(s["Estimate"]), SE = unname(s["Std. Error"]),
    p_LRT = anova(m0, m1)$`Pr(>Chisq)`[2])
}

assoc <- list(); ratio_rows <- list(); ratio_tests <- list()
for (ct in c("CM", "EC")) {
  pb <- collapse_region(read_tissue_pb(ct, "pseudobulk_by_tissue"), "broad", 100)
  k <- pb$meta$disease2 %in% c("donor", "DCM"); pb <- subset_pb(pb, k)
  y <- calcNormFactors(DGEList(as.matrix(pb$counts)))
  lc <- cpm(y, log = TRUE, prior.count = 1)
  d <- data.frame(pb$meta[, c("donor_id", "region", "disease2", "sex", "Primary.Genetic.Diagnosis")],
                  PDE4A = lc[ENS["PDE4A"], ], FLNA = lc[ENS["FLNA"], ],
                  cnt_PDE4A = pb$counts[ENS["PDE4A"], ], cnt_FLNA = pb$counts[ENS["FLNA"], ])
  d$disease2 <- factor(d$disease2, levels = c("donor", "DCM")); d$region <- factor(d$region, levels = c("RV", "LV"))
  write.csv(d, file.path(OUT, paste0(ct, "_per_sample_logCPM.csv")))
  for (grp in c("all", "donor", "DCM")) {
    dd <- if (grp == "all") d else d[d$disease2 == grp, ]
    covs <- c(if (grp == "all") "disease2", "region", "sex")
    a <- rm_corr(dd); a2 <- rm_corr(dd, TRUE); b <- lmm(dd, covs)
    dm <- aggregate(cbind(PDE4A, FLNA) ~ donor_id, dd, mean)
    bt <- suppressWarnings(cor.test(dm$PDE4A, dm$FLNA, method = "spearman", exact = FALSE))
    # LV only and RV only, one sample per donor, adjusted for disease (if 'all') + sex
    per_reg <- sapply(c("LV", "RV"), function(rg) {
      x <- dd[dd$region == rg, ]; f <- c(if (grp == "all") "disease2", "sex")
      ra <- resid(lm(as.formula(paste("PDE4A ~", paste(f, collapse = "+"))), x))
      rb <- resid(lm(as.formula(paste("FLNA ~", paste(f, collapse = "+"))), x))
      t <- suppressWarnings(cor.test(ra, rb, method = "spearman", exact = FALSE)); c(nrow(x), t$estimate, t$p.value) })
    assoc[[paste(ct, grp)]] <- data.frame(cell_type = ct, subset = grp,
      rmcorr_n_donors = a["n_donors"], rmcorr_n = a["n"], rmcorr_r = a["r_rm"], rmcorr_p = a["p"],
      rmcorr_regionadj_r = a2["r_rm"], rmcorr_regionadj_p = a2["p"],
      LMM_n_donors = b["n_donors"], LMM_n = b["n"], LMM_slope = b["slope"], LMM_SE = b["SE"], LMM_p = b["p_LRT"],
      between_donor_n = nrow(dm), between_donor_rho = unname(bt$estimate), between_donor_p = bt$p.value,
      LV_only_n = per_reg[1, "LV"], LV_only_rho_adj = per_reg[2, "LV"], LV_only_p = per_reg[3, "LV"],
      RV_only_n = per_reg[1, "RV"], RV_only_rho_adj = per_reg[2, "RV"], RV_only_p = per_reg[3, "RV"], row.names = NULL)
  }
  # ---- ratio PDE4A/FLNA ----
  d$ratio <- d$PDE4A - d$FLNA
  ratio_rows[[ct]] <- data.frame(cell_type = ct, d[, c("donor_id", "region", "disease2", "sex", "ratio")])
  for (rg in c("LV", "RV")) {
    x <- d[d$region == rg, ]
    w <- wilcox.test(ratio ~ disease2, x)
    l <- summary(lm(ratio ~ disease2 + sex, x))$coefficients["disease2DCM", ]
    # count-based: PDE4A reads out of (PDE4A + FLNA) reads, quasibinomial ~ disease + sex
    q <- summary(glm(cbind(cnt_PDE4A, cnt_FLNA) ~ disease2 + sex, family = quasibinomial, data = x))$coefficients["disease2DCM", ]
    bs <- replicate(2000, { i <- unlist(lapply(split(seq_len(nrow(x)), x$disease2), function(j) sample(j, length(j), TRUE)))
                            diff(tapply(x$ratio[i], x$disease2[i], mean)) })
    ratio_tests[[paste(ct, rg)]] <- data.frame(cell_type = ct, region = rg,
      n_donor = sum(x$disease2 == "donor"), n_DCM = sum(x$disease2 == "DCM"),
      mean_ratio_donor = mean(x$ratio[x$disease2 == "donor"]), mean_ratio_DCM = mean(x$ratio[x$disease2 == "DCM"]),
      delta_log2 = l["Estimate"], lm_SE = l["Std. Error"], lm_p = l["Pr(>|t|)"], wilcox_p = w$p.value,
      boot_delta_CI_low = quantile(bs, 0.025), boot_delta_CI_high = quantile(bs, 0.975),
      quasibinom_log2OR = q["Estimate"] / log(2), quasibinom_p = q["Pr(>|t|)"], row.names = NULL)
  }
}
A <- do.call(rbind, assoc); RT <- do.call(rbind, ratio_tests)
write.csv(A, file.path(OUT, "PDE4A_FLNA_association.csv"), row.names = FALSE)
write.csv(RT, file.path(OUT, "PDE4A_FLNA_ratio_tests.csv"), row.names = FALSE)
# edgeR logFCs from results_broad, for reference
lf <- do.call(rbind, lapply(c("CM_LV_DCM_vs_donor", "CM_RV_DCM_vs_donor", "EC_LV_DCM_vs_donor", "EC_RV_DCM_vs_donor"), function(nm) {
  e <- read.csv(file.path("results_broad", paste0(nm, "_edgeR_all.csv")))
  data.frame(contrast = nm, PDE4A_logFC = e$logFC[match("PDE4A", e$symbol)], PDE4A_FDR = e$FDR[match("PDE4A", e$symbol)],
             FLNA_logFC = e$logFC[match("FLNA", e$symbol)], FLNA_FDR = e$FDR[match("FLNA", e$symbol)]) }))
lf$difference <- lf$PDE4A_logFC - lf$FLNA_logFC
write.csv(lf, file.path(OUT, "edgeR_logFC_PDE4A_FLNA.csv"), row.names = FALSE)
R <- do.call(rbind, ratio_rows); R$disease2 <- factor(R$disease2, levels = c("donor", "DCM"))
p <- ggplot(R, aes(region, ratio, fill = disease2)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.65) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.9) +
  facet_wrap(~ cell_type, scales = "free_y") + scale_fill_manual(values = c(donor = "#4DBBD5", DCM = "#E64B35")) +
  theme_classic() + labs(y = "log2 PDE4A / FLNA (logCPM difference)", x = NULL, fill = NULL,
                         title = "PDE4A : FLNA transcript ratio per sample (region-split pseudobulk)")
ggsave(file.path(OUT, "PDE4A_FLNA_ratio_per_sample.png"), p, width = 7, height = 4, dpi = 300)
options(width = 250); print(A, digits = 3); print(RT, digits = 3); print(lf, digits = 3)
