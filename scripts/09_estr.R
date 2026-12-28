# Intronic eSTRs, BH correction and PC1 sensitivity | Fig. S1, Table S11
# Run from the repository root with Rscript run.R 09.

suppressPackageStartupMessages({
  library(data.table)
  library(vcfR)
  library(ggplot2)
})

t0 <- Sys.time()

# ---- 0. paths ---------------------------------------------------------------
expr_path      <- prior("08", "expression_for_eSTR.tsv")
cov_path       <- prior("08", "eSTR_covariates.tsv")
gene_info_path <- prior("08", "gene_info_eSTR.tsv")
vcf_path       <- input("pstr.rna.recode.vcf.gz")
ann_path       <- prior("02", "STR_annotation_group.txt")

out_catalog      <- "eSTRs_catalog.tsv"
out_rv           <- "mapping_summary.txt"

stopifnot(file.exists(expr_path), file.exists(cov_path),
          file.exists(gene_info_path), file.exists(vcf_path),
          file.exists(ann_path))

rv <- character()
add <- function(...) { rv[length(rv)+1L] <<- sprintf(...) }
strip_ver <- function(x) sub("\\.\\d+$", "", x)

# ---- 1. expression + covariates --------------------------------------------
expr_dt  <- fread(expr_path)
genes    <- expr_dt$Geneid
expr_mat <- as.matrix(expr_dt[, -1])
rownames(expr_mat) <- genes

cov <- fread(cov_path)
stopifnot(all(cov$ID %in% colnames(expr_mat)))
expr_mat <- expr_mat[, cov$ID, drop = FALSE]
add("[INPUT] expression: %d genes x %d samples", nrow(expr_mat), ncol(expr_mat))

rownames(expr_mat) <- strip_ver(rownames(expr_mat))
genes <- rownames(expr_mat)

# ---- 2. STR annotation -----------------------------------------------------
ann <- fread(ann_path)
add("[ANN] columns: %s", paste(colnames(ann), collapse = ", "))

# locate the locus-ID column
locus_col <- NULL
for (cand in c("locus", "ID", "locus_id", "STR_id")) {
  if (cand %in% colnames(ann)) { locus_col <- cand; break }
}
if (is.null(locus_col))
  stop("Cannot find locus ID column in annotation (tried locus / ID / locus_id / STR_id). ",
       "Got: ", paste(colnames(ann), collapse = ", "))
add("[ANN] using '%s' as locus key", locus_col)

gene_col   <- if ("gene_id"     %in% colnames(ann)) "gene_id"     else stop("No gene_id column in annotation")
region_col <- if ("final_group" %in% colnames(ann)) "final_group" else stop("No final_group column in annotation")

# ---- 2b. gene ID format detection + NM -> ENSG mapping (if needed) ---------
# featureCounts used GENCODE GTF -> gene IDs are ENSG######.
# Resolve transcript accessions with the archived RefSeq-to-Ensembl table.
sample_ids <- na.omit(ann[[gene_col]])
sample_ids <- sample_ids[sample_ids != "" & sample_ids != "-"]
is_refseq <- mean(grepl("^NM_|^NR_|^XM_|^XR_", sample_ids)) > 0.5
add("[ANN] gene_id format: %s (example: %s)",
    if (is_refseq) "RefSeq NM/NR" else "other (ENSG or symbol)",
    head(sample_ids, 1))

# Reuse the analysis-time accession mapping. Different genome annotation
# releases can change the set of tested pairs even with identical expression.
if (is_refseq) {
  ids <- fread(file.path(base, "reference", "refseq_ensembl.tsv"), colClasses = "character")
  stopifnot(!anyDuplicated(ids$refseq), !anyNA(ids$ensembl))
  lu_nm2ensg <- setNames(ids$ensembl, ids$refseq)
  ann[, gene_id_mapped := lu_nm2ensg[strip_ver(get(gene_col))]]
  n_mapped <- sum(!is.na(ann$gene_id_mapped))
  add("[MAP] RefSeq to ENSG (archived identifiers): %d / %d IDs mapped (%.1f%%)",
      n_mapped, nrow(ann), 100 * n_mapped / nrow(ann))
  cat(sprintf("  Mapped %d / %d RefSeq IDs (%.1f%%)\n", n_mapped, nrow(ann),
              100 * n_mapped / nrow(ann)))
  # override gene_id_strip with ENSG values where available
  ann[, gene_id_strip_ensg := strip_ver(gene_id_mapped)]
  # use ENSG-mapped ID as the effective gene identifier
  gene_col_eff <- "gene_id_strip_ensg"
} else {
  # already ENSG (or symbol); strip_ver applied later per the existing logic
  gene_col_eff <- gene_col
  ann[, gene_id_strip_ensg := strip_ver(get(gene_col))]
}

# Filter to intronic STRs with gene_id in expressed set
# use gene_id_strip_ensg (ENSG IDs after mapping, or stripped ENSG if already ENSG)
ann[, gene_id_strip := gene_id_strip_ensg]   # unify column name for downstream code
ann_intron <- ann[get(region_col) == "intron"]
add("[FILTER] all intronic pSTRs: %d", nrow(ann_intron))
ann_intron <- ann_intron[!is.na(gene_id_strip) & gene_id_strip != ""]
add("[FILTER] intronic with annotated gene_id: %d", nrow(ann_intron))
ann_intron <- ann_intron[gene_id_strip %in% genes]
add("[FILTER] intronic with gene in expression set: %d", nrow(ann_intron))

# ---- 3. load VCF and build dosage matrix from GB ---------------------------
cat("Reading VCF (may take ~1-2 min)...\n")
vcf      <- read.vcfR(vcf_path, verbose = FALSE)
vcf_loci <- getID(vcf)
ref_bp   <- nchar(getREF(vcf))
add("[VCF] loci: %d", length(vcf_loci))
if (any(is.na(vcf_loci)) || any(vcf_loci == ""))
  warning(sum(is.na(vcf_loci) | vcf_loci == ""), " VCF records have missing ID; ",
          "annotation-side matching uses the ID field.")

cat("Extracting GB and computing dosage...\n")
gb_mat  <- extract.gt(vcf, element = "GB")
add("[VCF] samples: %d", ncol(gb_mat))

# Parse "a|b" or "a/b" -> two integers (bp difference from REF); NA otherwise
gb_vec <- as.vector(gb_mat)
a <- suppressWarnings(as.integer(sub("^(-?\\d+)[|/].+$", "\\1", gb_vec)))
b <- suppressWarnings(as.integer(sub("^.+[|/](-?\\d+)$", "\\1", gb_vec)))
diff_sum <- a + b
diff_mat <- matrix(diff_sum, nrow = nrow(gb_mat), ncol = ncol(gb_mat),
                   dimnames = dimnames(gb_mat))
dosage <- diff_mat + 2L * ref_bp
add("[VCF] dosage matrix built (bp scale)")

# ---- 4. sample alignment ----------------------------------------------------
common <- intersect(colnames(dosage), colnames(expr_mat))
if (length(common) < 100) {
  cat("First VCF samples:  ", head(colnames(dosage),  5), "\n")
  cat("First expr samples: ", head(colnames(expr_mat), 5), "\n")
  stop("Fewer than 100 common samples between VCF and expression. ",
       "Check sample naming.")
}
add("[ALIGN] common samples (VCF n expr): %d", length(common))
dosage   <- dosage[, common, drop = FALSE]
expr_mat <- expr_mat[, common, drop = FALSE]
cov_sub  <- as.data.frame(cov[match(common, cov$ID), ])

# ---- 5. locus alignment (annotation -> VCF) --------------------------------
ann_intron[, vcf_idx := match(get(locus_col), vcf_loci)]
n_lost <- sum(is.na(ann_intron$vcf_idx))
add("[ALIGN] intronic loci not found in VCF: %d (dropped)", n_lost)
ann_intron <- ann_intron[!is.na(vcf_idx)]
add("[ALIGN] intronic loci after VCF match: %d", nrow(ann_intron))

# ---- 6. STR-level QC filter -------------------------------------------------
d_sub    <- dosage[ann_intron$vcf_idx, , drop = FALSE]
n_geno   <- rowSums(!is.na(d_sub))
n_levels <- vapply(seq_len(nrow(d_sub)),
                   function(i) length(unique(na.omit(d_sub[i, ]))),
                   integer(1))
keep_locus <- n_geno >= 0.8 * ncol(d_sub) & n_levels >= 3L
add("[FILTER] loci passing QC (>=80%% genotyping, >=3 dosage levels): %d / %d",
    sum(keep_locus), length(keep_locus))
ann_intron <- ann_intron[keep_locus]
d_sub      <- d_sub[keep_locus, , drop = FALSE]
n_geno     <- n_geno[keep_locus]
n_levels   <- n_levels[keep_locus]
n_tests    <- nrow(ann_intron)
add("[TESTS] STR-gene pairs to test: %d", n_tests)

# ---- 7. fit linear models (fast: .lm.fit + chol2inv) -----------------------
# Build base X (without dosage; same for every locus)
pcs_in_cov <- grep("^PC", colnames(cov_sub), value = TRUE)
pcs_use    <- pcs_in_cov                        # keep ALL PCs (PC1..PCk): they absorb latent technical variation (incl. library-prep / collection-time differences); no explicit cohort term
add("[MODEL] expr ~ dosage + sex + %s  (all PCs retained; PC1 absorbs the technical axis, no cohort term)",
    paste(pcs_use, collapse = " + "))
cov_sub$sex    <- factor(cov_sub$sex)
cov_sub$cohort <- factor(cov_sub$cohort)        # kept only for plot colouring below, NOT a model covariate
fmla   <- as.formula(paste("~ sex +", paste(pcs_use, collapse = " + ")))
X_base <- model.matrix(fmla, data = cov_sub)
add("[MODEL] base design matrix: %d samples x %d columns", nrow(X_base), ncol(X_base))

beta_v <- rep(NA_real_, n_tests)
se_v   <- rep(NA_real_, n_tests)
t_v    <- rep(NA_real_, n_tests)
p_v    <- rep(NA_real_, n_tests)
n_v    <- integer(n_tests)

cat("Fitting", n_tests, "linear models...\n")
report_every <- max(1L, n_tests %/% 10L)
for (i in seq_len(n_tests)) {
  d  <- d_sub[i, ]
  ok <- !is.na(d)
  if (sum(ok) < 30L) next
  g  <- ann_intron$gene_id_strip[i]
  y  <- expr_mat[g, ok]
  if (any(is.na(y))) {
    ok2 <- !is.na(y)
    y   <- y[ok2]
    d_ok <- d[ok][ok2]
    Xi  <- cbind(d = d_ok, X_base[ok, , drop = FALSE][ok2, , drop = FALSE])
  } else {
    Xi  <- cbind(d = d[ok], X_base[ok, , drop = FALSE])
  }
  if (length(y) < 30L) next
  fit <- tryCatch(.lm.fit(Xi, y), error = function(e) NULL)
  if (is.null(fit)) next
  rss  <- sum(fit$residuals^2)
  df.r <- length(y) - ncol(Xi)
  if (df.r < 1L) next
  XtX_inv <- tryCatch(chol2inv(chol(crossprod(Xi))), error = function(e) NULL)
  if (is.null(XtX_inv)) next
  se_d   <- sqrt(XtX_inv[1, 1] * rss / df.r)
  beta_d <- fit$coefficients[1]
  t_d    <- beta_d / se_d
  p_d    <- 2 * pt(abs(t_d), df = df.r, lower.tail = FALSE)
  beta_v[i] <- beta_d
  se_v[i]   <- se_d
  t_v[i]    <- t_d
  p_v[i]    <- p_d
  n_v[i]    <- length(y)
  if (i %% report_every == 0L)
    cat(sprintf("  %d / %d (%.0f%%)\n", i, n_tests, 100 * i / n_tests))
}

# ---- 8. results table + BH FDR ---------------------------------------------
results <- data.table(
  locus            = ann_intron[[locus_col]],
  gene_id          = ann_intron[[gene_col]],      # original annotation ID (RefSeq NM_/NR_ or ENSG)
  gene_ensg        = ann_intron$gene_id_strip,    # ENSG key used to index expr_mat (post NM->ENSG mapping)
  n                = n_v,
  n_dosage_levels  = n_levels,
  genotyping_rate  = n_geno / ncol(dosage),
  beta_bp          = beta_v,
  se               = se_v,
  t                = t_v,
  p                = p_v
)
# carry useful annotation columns through if present
for (ec in c("biotype", "motif", "period", "Chr", "Start", "End",
             "intergenic_subtype")) {
  if (ec %in% colnames(ann_intron)) results[, (ec) := ann_intron[[ec]]]
}
results <- results[!is.na(p)]
results[, fdr := p.adjust(p, method = "BH")]
results[, is_eSTR_005 := fdr < 0.05]
results[, is_eSTR_010 := fdr < 0.10]
setorder(results, p)

n_05 <- sum(results$is_eSTR_005)
n_10 <- sum(results$is_eSTR_010)
add("[RESULT] tests completed: %d", nrow(results))
add("[RESULT] eSTRs at FDR<0.05: %d (%.2f%%)", n_05, 100 * n_05 / nrow(results))
add("[RESULT] eSTRs at FDR<0.10: %d (%.2f%%)", n_10, 100 * n_10 / nrow(results))
add("[RESULT] direction at FDR<0.05: longer-STR-up=%d, longer-STR-down=%d",
    sum(results$is_eSTR_005 & results$beta_bp > 0),
    sum(results$is_eSTR_005 & results$beta_bp < 0))
if (n_05 > 0) {
  abs_b <- abs(results[is_eSTR_005 == TRUE]$beta_bp)
  add("[RESULT] eSTR effect size |beta| (bp^-1, INT-norm scale): median %.3f, IQR %.3f-%.3f",
      median(abs_b), quantile(abs_b, 0.25), quantile(abs_b, 0.75))
}

# ---- 9. write outputs ------------------------------------------------------
fwrite(results, out_catalog, sep = "\t")
add("[OUTPUT] full catalog: %s", out_catalog)

writeLines(c(
  sprintf("# eSTR mapping summary (auto-generated %s)",
          format(Sys.time(), "%Y-%m-%d %H:%M")),
  rv,
  sprintf("# Run time: %.1f min",
          as.numeric(difftime(Sys.time(), t0, units = "mins")))
), out_rv)

cat(sprintf("\nDone in %.1f min.\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# Fit alternative models on the same STR-gene pairs as the primary analysis.
# Model A replaces PC1 with cohort. Model C uses both cohort and PC1.
suppressPackageStartupMessages(library(data.table))

stopifnot(exists("d_sub"), exists("expr_mat"), exists("cov_sub"),
          exists("ann_intron"), exists("results"), exists("locus_col"))

# covariates available (cov_sub already has sex, cohort as factors + PC1..PCk)
pcs_all <- grep("^PC", colnames(cov_sub), value = TRUE)        # PC1..PC9
if (!is.factor(cov_sub$sex))    cov_sub$sex    <- factor(cov_sub$sex)
if (!is.factor(cov_sub$cohort)) cov_sub$cohort <- factor(cov_sub$cohort)

# ---- refit the dosage coefficient for every pair, given a covariate formula --
# Mirrors eSTR_02 section 7 exactly; only the base design matrix changes.
fit_dosage <- function(fmla, min_n = 30L) {
  X_base <- model.matrix(fmla, data = cov_sub)
  nL     <- nrow(d_sub)
  beta   <- rep(NA_real_, nL); pval <- rep(NA_real_, nL)
  for (i in seq_len(nL)) {
    d  <- d_sub[i, ]; ok <- !is.na(d)
    if (sum(ok) < min_n) next
    g  <- ann_intron$gene_id_strip[i]
    if (is.na(g) || !(g %in% rownames(expr_mat))) next
    y  <- expr_mat[g, ok]
    ok2 <- !is.na(y); y <- y[ok2]
    if (length(y) < min_n) next
    Xi  <- cbind(d = d[ok][ok2], X_base[ok, , drop = FALSE][ok2, , drop = FALSE])
    fit <- tryCatch(.lm.fit(Xi, y), error = function(e) NULL); if (is.null(fit)) next
    rss  <- sum(fit$residuals^2); df.r <- length(y) - ncol(Xi); if (df.r < 1L) next
    iv   <- tryCatch(chol2inv(chol(crossprod(Xi))), error = function(e) NULL); if (is.null(iv)) next
    se   <- sqrt(iv[1, 1] * rss / df.r)
    beta[i] <- fit$coefficients[1]
    pval[i] <- 2 * pt(abs(beta[i] / se), df = df.r, lower.tail = FALSE)
  }
  data.table(locus     = ann_intron[[locus_col]],
             gene_ensg = ann_intron$gene_id_strip,
             beta = beta, p = pval, fdr = p.adjust(pval, "BH"))[!is.na(p)]
}

specs <- list(
  A_cohort_PC2_9   = as.formula(paste("~ sex + cohort +",
                                       paste(setdiff(pcs_all, "PC1"), collapse = " + "))),
  B_PC1_9_noCohort = as.formula(paste("~ sex +", paste(pcs_all, collapse = " + "))),
  C_cohort_PC1_9   = as.formula(paste("~ sex + cohort +", paste(pcs_all, collapse = " + ")))
)

cat("Refitting 685 pairs under 3 batch-control specs...\n")
fits <- lapply(specs, fit_dosage)

# ---- compare each spec to the primary (B = PC1..PC9, no cohort) --------------
base <- fits[["B_PC1_9_noCohort"]]
hits_base <- base[fdr < 0.10]$locus
cmp <- rbindlist(lapply(names(fits), function(nm) {
  f <- fits[[nm]]
  m <- merge(base[, .(locus, gene_ensg, beta0 = beta, p0 = p)],
             f[,    .(locus, gene_ensg, beta1 = beta, p1 = p)],
             by = c("locus", "gene_ensg"))
  hits <- f[fdr < 0.10]$locus
  data.table(
    spec             = nm,
    n_pairs          = nrow(f),
    beta_rho         = round(cor(m$beta0, m$beta1, method = "spearman"), 4),
    neglogp_rho      = round(cor(-log10(m$p0), -log10(m$p1), method = "spearman"), 4),
    n_FDR_lt_0.10    = length(hits),
    overlap_with_primary = length(intersect(hits_base, hits)))
}))

cat("\n================ batch-handling sensitivity ================\n")
print(cmp)
cat("\nPrimary (B, PC1..PC9 no cohort) FDR<0.10 hits:", length(hits_base), "\n")
cat("Interpretation: beta_rho and neglogp_rho near 1.0, plus near-complete\n",
    "overlap with the primary, mean the eSTRs are robust to how batch is handled.\n", sep = "")

fwrite(cmp, "eSTR_sensitivity_PC1_vs_cohort.tsv", sep = "\t")
cat("\n[OUTPUT] eSTR_sensitivity_PC1_vs_cohort.tsv\n")
library(patchwork)
library(ggplot2)
#   results (ordered by p), ann_intron, d_sub, expr_mat, cov_sub
#   (re-derives locus_col / gene_col to be safe).
library(ggplot2); library(patchwork)

theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(axis.title = element_text(colour = "black", size = 9),
        axis.text  = element_text(colour = "black", size = 8),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        legend.key.size = unit(3, "mm"),
        plot.title    = element_text(face = "italic", size = 9),
        plot.subtitle = element_text(size = 7, colour = "grey30"),
        plot.tag      = element_text(face = "bold", size = 11))

# ENSG -> gene symbol for the CURRENT top-3 (verify the order matches results!)
sym_map     <- c(ENSG00000156110 = "ADK", ENSG00000188647 = "PTAR1", ENSG00000144118 = "RALB")
cohort_cols <- c(R = "#264653", VB = "#E76F51")

locus_col <- if ("locus" %in% colnames(ann_intron)) "locus" else
             if ("ID" %in% colnames(ann_intron)) "ID" else
             if ("locus_id" %in% colnames(ann_intron)) "locus_id" else "STR_id"
gene_col  <- "gene_id"

top_n  <- min(3L, nrow(results))
panels <- vector("list", top_n)
for (i in seq_len(top_n)) {
  locus_i <- results$locus[i]; gene_i <- results$gene_id[i]; ensg_i <- results$gene_ensg[i]
  idx <- which(ann_intron[[locus_col]] == locus_i & ann_intron[[gene_col]] == gene_i)[1]
  if (is.na(idx)) next
  g <- ensg_i
  if (is.na(g) || !nzchar(g)) g <- ann_intron$gene_id_strip[idx]
  if (is.na(g) || !(g %in% rownames(expr_mat))) next
  d <- d_sub[idx, ]; y <- expr_mat[g, ]
  ok <- !is.na(d) & !is.na(y)
  if (sum(ok) < 2L) next
  df_plot <- data.frame(dosage = d[ok], expr = y[ok], cohort = cov_sub$cohort[ok])
  sym <- if (!is.na(ensg_i) && ensg_i %in% names(sym_map)) sym_map[[ensg_i]] else g
  sub <- sprintf("\u03b2 = %+.3f per bp    FDR = %.1e    n = %d",
                 results$beta_bp[i], results$fdr[i], sum(ok))
  sub <- gsub("e-", "e\u2212", sub)               # tidy minus in the exponent
  panels[[i]] <- ggplot(df_plot, aes(dosage, expr)) +
    geom_point(aes(colour = cohort), alpha = 0.65, size = 1.3) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", linewidth = 0.5) +
    scale_colour_manual(values = cohort_cols, name = "Cohort") +
    labs(title = sym, subtitle = sub, x = "STR length (bp)", y = "Inverse-normal expression") +
    theme_jgg
}
panels <- panels[!vapply(panels, is.null, logical(1))]

figS18 <- wrap_plots(panels, nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "bottom")
ggsave("FigS1.pdf", figS18, width = 12, height = 4.2, device = cairo_pdf)
