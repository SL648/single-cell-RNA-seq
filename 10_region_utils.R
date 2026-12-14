# Region-aware pseudobulk helpers (fix for the old donor-pooled export).
# Reads the donor x tissue export written by 01_build_pseudobulk_by_tissue.py
# and collapses it into donor x region samples.

read_tissue_pb <- function(ct, pb_dir) {
  p <- function(x) file.path(pb_dir, paste0(ct, "_tissue.", x))
  mtx <- Matrix::readMM(p("counts.mtx"))
  genes <- read.delim(p("genes.tsv"), header = FALSE, stringsAsFactors = FALSE)
  samples <- read.delim(p("samples.tsv"), header = FALSE, stringsAsFactors = FALSE)$V1
  meta <- read.csv(p("meta.csv"), row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(mtx) <- genes$V1
  colnames(mtx) <- samples
  meta <- meta[samples, , drop = FALSE]
  stopifnot(identical(rownames(meta), colnames(mtx)))
  list(counts = methods::as(mtx, "CsparseMatrix"), meta = meta)
}

# lv_def = "broad"    : LV = Region_x == "LV" (LV free wall + septum + apex)
# lv_def = "freewall" : LV = tissue == "heart left ventricle" only
# RV is Region_x == "RV" in both. Threshold applied AFTER collapsing.
collapse_region <- function(tpb, lv_def = c("broad", "freewall"), min_cells = 100) {
  lv_def <- match.arg(lv_def)
  m <- tpb$meta
  region <- rep(NA_character_, nrow(m))
  region[m$Region_x == "RV"] <- "RV"
  if (lv_def == "broad") {
    region[m$Region_x == "LV"] <- "LV"
  } else {
    region[m$Region_x == "LV" & m$tissue == "heart left ventricle"] <- "LV"
  }
  keep <- !is.na(region)
  key <- paste(m$donor_id, region, sep = "__")
  key[!keep] <- NA
  ukey <- unique(key[keep])
  G <- Matrix::sparseMatrix(i = match(key[keep], ukey), j = which(keep), x = 1,
                            dims = c(length(ukey), ncol(tpb$counts)))
  counts <- tpb$counts %*% Matrix::t(G)
  colnames(counts) <- ukey
  first <- match(ukey, key)
  meta <- m[first, c("donor_id", "disease", "Primary.Genetic.Diagnosis", "sex"), drop = FALSE]
  meta$region <- region[first]
  meta$n_cells <- as.numeric(G %*% m$n_cells)
  meta$tissues <- vapply(ukey, function(k) paste(sort(m$tissue[which(key == k)]), collapse = "+"), "")
  rownames(meta) <- ukey
  ok <- meta$n_cells >= min_cells
  message(sprintf("collapse_region(%s): %d donor x region samples, %d pass >= %d cells",
                  lv_def, length(ok), sum(ok), min_cells))
  meta <- add_disease2(meta)
  meta$Primary.Genetic.Diagnosis <- clean_genotype(meta$Primary.Genetic.Diagnosis)
  # keep old column name so the existing contrast code reads naturally
  meta$Region_x <- meta$region
  list(counts = counts[, ok, drop = FALSE], meta = meta[ok, , drop = FALSE])
}

# Paired LV vs RV within the same donors: ~ donor_id + region, test regionLV.
run_paired_lv_rv <- function(pb, keep) {
  pb2 <- subset_pb(pb, keep)
  both <- names(which(tapply(pb2$meta$region, pb2$meta$donor_id,
                             function(r) all(c("LV", "RV") %in% r))))
  pb2 <- subset_pb(pb2, pb2$meta$donor_id %in% both)
  if (length(both) < 3) {
    message("Skip paired LV vs RV: only ", length(both), " donors with both regions")
    return(NULL)
  }
  meta <- pb2$meta
  meta$donor_id <- factor(meta$donor_id)
  meta$region <- factor(meta$region, levels = c("RV", "LV"))
  design <- model.matrix(~ donor_id + region, data = meta)
  y <- DGEList(counts = as.matrix(pb2$counts))
  y <- y[filterByExpr(y, group = meta$region), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  res <- glmQLFTest(fit, coef = "regionLV")
  deg <- topTags(res, n = Inf)$table
  deg$ensembl <- rownames(deg)
  deg <- add_symbol_from_ensembl(deg, "ensembl")
  message("Paired LV vs RV: ", length(both), " donors")
  list(meta = meta, design = design, deg = deg, res = res, n_pairs = length(both))
}
