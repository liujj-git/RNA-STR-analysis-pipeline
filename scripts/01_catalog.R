# Catalogue, ploidy flags, read depth and call rates | Fig. 2, S2-S5
# Run from the repository root with Rscript run.R 01.

library(dplyr)      # left_join
library(readxl)
library(vcfR)
library(ggplot2)
library(ggpubr)     # stat_compare_means, stat_cor
library(pheatmap)
library(ggsci)      # lancet palette

## ---- shared plot theme ------------------------------------------------------
base_theme <- theme_bw() +
  theme(axis.title   = element_text(face = "bold", colour = "black", size = 15),
        axis.title.x = element_text(face = "bold", colour = "black", size = 12),
        axis.title.y = element_text(face = "bold", colour = "black", size = 12),
        axis.text.x  = element_text(face = "bold", colour = "black", size = 10),
        axis.text.y  = element_text(face = "bold", colour = "black", size = 10))

period_levels <- 2:6
period_labels <- c("Di", "Tri", "Tetra", "Penta", "Hexa")
group_levels  <- c("polymorphic", "monomorphic")
fct_period <- function(x) factor(x, levels = period_levels, labels = period_labels)
fct_group  <- function(x) factor(x, levels = group_levels)

# 0. Inputs
unrelated_individuals <- read_excel(input("VBsampleinfo.xlsx"), sheet = "unrelated_individuals")
colnames(unrelated_individuals) <- unrelated_individuals[1, ]
unrelated_individuals <- unrelated_individuals[-1, ]

sample_gender <- read_excel(input("VBsampleinfo.xlsx"), sheet = "total")
colnames(sample_gender) <- sample_gender[1, ]
sample_gender <- sample_gender[-1, ]
unrelated_individuals$gender <-
  sample_gender$gender[match(unrelated_individuals$ID, sample_gender$ID)]

n_total <- nrow(unrelated_individuals)
n_male  <- sum(unrelated_individuals$gender == "male")

# config cols: 1 chr | 2 start | 3 end | 4 period | 5 copy_number | 6 locus | 7 motif
config <- read.table(input("GRCh38.hipstr_reference.refine.bed"))
config$reference_allele_length <- config[, 3] - config[, 2] + 1   # 1-based inclusive

wrong_locus <- read.table(input("1_expression/removedlocus_with_wrongallele.txt"), fill = TRUE)

raw_vcf <- read.vcfR(input("1_expression/hipstr.filtered.rna.vcf.gz"))
GT <- extract.gt(raw_vcf)
GT <- GT[!rownames(GT) %in% wrong_locus[, 1],
         colnames(GT) %in% unrelated_individuals$ID]
DP <- extract.gt(raw_vcf, element = "DP")
DP <- DP[, colnames(DP) %in% unrelated_individuals$ID]
rm(raw_vcf)

# 1. Genotyping rate + pSTR / mSTR classification
# The original Y screen used the male denominator and all observed calls.
# Audit male calls separately below. X uses the full cohort.
gr_df <- data.frame(counts = apply(GT, 1, function(x) sum(!is.na(x))))
gr_df$chr   <- config[match(rownames(gr_df), config[, 6]), 1]
gr_df$denom <- ifelse(gr_df$chr == "Y", n_male, n_total)
gr_df$genotyping_rate <- gr_df$counts / gr_df$denom

gr_threshold <- 0.5
locus_with_sufficient_gr <- rownames(gr_df)[gr_df$genotyping_rate >= gr_threshold]

expressed_locus    <- rownames(gr_df)[gr_df$genotyping_rate != 0]
loci_no_expression <- config[!config[, 6] %in% expressed_locus, -ncol(config)]
colnames(loci_no_expression) <-
  c("Chr", "Start", "End", "Motif_length", "Copy_Number", "Locus", "Motif_Sequence")
write.table(loci_no_expression, "Loci_withnoexpression.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

GT <- GT[rownames(GT) %in% locus_with_sufficient_gr, ]

# polymorphic (pSTR) = >1 DISTINCT GENOTYPE observed across the cohort;
# monomorphic (mSTR) = a single genotype shared by all genotyped individuals.
# QC (Section 4) reports the only locus where this differs from an allele-level
# definition. Keeping this definition preserves 24,013 / 20,315.
is_het <- function(gt) length(unique(strsplit(gt, "\\|")[[1]])) > 1
genotype_summary <- function(x) {
  g   <- na.omit(x)
  het <- vapply(g, is_het, logical(1))
  data.frame(genotype_types = length(unique(g)),
             genotype_counts = length(g),
             het_counts      = sum(het),
             Heterozygosity  = sum(het) / length(g))
}
genotype_types_df <- do.call(rbind, apply(GT, 1, genotype_summary))
rownames(genotype_types_df) <- rownames(GT)

polymorphism_group <- data.frame(
  locus = rownames(genotype_types_df),
  group = ifelse(genotype_types_df$genotype_types != 1, "polymorphic", "monomorphic"))

# 2. STR expression (locus-level mean DP)
# DP = mean read depth across the FULL cohort, non-genotyped samples = 0.
# This is locus- and cohort-level (NOT allele-resolved) and blends expression
# with detectability; see Methods note and the new allelic-balance analysis.
DP <- DP[rownames(DP) %in% locus_with_sufficient_gr, ]
stopifnot(nrow(DP) == nrow(GT))
DP[is.na(DP)] <- 0
dp_num <- apply(DP, 2, as.numeric)
rownames(dp_num) <- rownames(DP)
DP <- data.frame(locus = rownames(DP), dp_num, check.names = FALSE)

expr_df <- data.frame(
  locus  = DP$locus,
  meanDP = rowMeans(DP[, -1]),
  group  = polymorphism_group$group[match(DP$locus, polymorphism_group$locus)])
expr_df$period_size <- config[match(expr_df$locus, config[, 6]), 4]
expr_df$reference_allele_length <-
  config[match(expr_df$locus, config[, 6]), "reference_allele_length"]
coords <- config[match(expr_df$locus, config[, 6]), c(1, 2, 3, 6)]
colnames(coords) <- c("chr", "start", "end", "locus")
expr_df <- left_join(expr_df, coords, by = "locus")
expr_df <- expr_df[order(expr_df$meanDP, decreasing = TRUE), ]

write.table(expr_df, "locus_list.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(expr_df$locus[expr_df$group == "polymorphic"], "locus_list.polymorphic.txt",
            col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")

# 3. Figures
fig1 <- polymorphism_group
fig1$genotyping_rate <- gr_df$genotyping_rate[match(fig1$locus, rownames(gr_df))]
fig1$Heterozygosity  <- genotype_types_df$Heterozygosity[match(fig1$locus, rownames(genotype_types_df))]
fig1$meanDP          <- expr_df$meanDP[match(fig1$locus, expr_df$locus)]
fig1$period_size     <- config[match(fig1$locus, config[, 6]), 4]
fig1$reference_allele_length <- config[match(fig1$locus, config[, 6]), "reference_allele_length"]
fig1$period_f <- fct_period(fig1$period_size)
fig1$group_f  <- fct_group(fig1$group)

# The initial screen used all called genotypes and the male denominator for Y.
# Recount males only for the audit. Do not change cohort membership or infer ploidy.
male <- as.character(unrelated_individuals$ID[unrelated_individuals$gender == "male"])
stopifnot(length(male) == n_male, !anyNA(male), !anyDuplicated(male),
          all(male %in% colnames(GT)), ncol(GT) == n_total)
ix <- match(expr_df$locus, rownames(GT))
stopifnot(!anyNA(ix), !anyDuplicated(expr_df$locus))
chr <- sub("^chr", "", as.character(expr_df$chr))
y <- chr == "Y"
calls_male <- rep(NA_integer_, nrow(expr_df))
calls_male[y] <- rowSums(!is.na(GT[ix[y], male, drop = FALSE]))
below <- y & (calls_male / n_male < gr_threshold)
in_interval <- function(chrs, left, right) {
  hit <- chr %in% chrs & expr_df$start <= right & expr_df$end >= left
  if (any(hit & (expr_df$start < left | expr_df$end > right)))
    stop("A locus crosses a PAR boundary")
  hit
}
par_hit <- in_interval(c("X","Y"), 10001, 2781479) |
           in_interval("X", 155701383, 156030895) |
           in_interval("Y", 56887903, 57217415)
flagged <- chr %in% c("X","Y") & !par_hit & expr_df$group == "polymorphic"
flag <- rep(NA_character_, nrow(expr_df))
flag[flagged] <- "Non-PAR pSTR"
flag[below] <- "Male genotyping rate <50%"
flag[below & flagged] <- "Non-PAR pSTR (male genotyping rate <50%)"
qc <- data.frame(locus = expr_df$locus, chr = chr, group = expr_df$group,
                 initial_rate = gr_df$genotyping_rate[match(expr_df$locus, rownames(gr_df))],
                 PAR = par_hit, male_Y_calls = calls_male, male_Y_rate = calls_male / n_male,
                 sex_chromosome_flag = flag)
write.table(qc, "chromosome_flags.tsv", quote = FALSE, sep = "\t", row.names = FALSE)

brks <- c(0, 20, 50, 100)
bin_labels <- c(sprintf("(%d,%d]", brks[-length(brks)], brks[-1]), sprintf(">%d", brks[length(brks)]))
dp_bin_df <- do.call(rbind, lapply(period_levels, function(ms) {
  do.call(rbind, lapply(group_levels, function(grp) {
    sub <- fig1[fig1$period_size == ms & fig1$group == grp, ]
    do.call(rbind, lapply(seq_along(brks), function(k) {
      if (k < length(brks)) {
        sel <- sub$reference_allele_length > brks[k] & sub$reference_allele_length <= brks[k + 1]
        lab <- sprintf("(%d,%d]", brks[k], brks[k + 1])
      } else {
        sel <- sub$reference_allele_length > brks[k]; lab <- sprintf(">%d", brks[k])
      }
      data.frame(group = grp, motif_length = period_labels[ms - 1],
                 reference_allele_length = lab,
                 n_loci = sum(sel), meanDP = mean(sub$meanDP[sel]))
    }))
  }))
}))
write.table(dp_bin_df, "FigS3_depth_bins.tsv",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

dp_bin_df$label  <- ifelse(is.na(dp_bin_df$meanDP), "NA", round(dp_bin_df$meanDP, 2))
dp_bin_df$motif_length <- factor(dp_bin_df$motif_length, levels = period_labels)
dp_bin_df$group  <- fct_group(dp_bin_df$group)
dp_bin_df$reference_allele_length <- factor(dp_bin_df$reference_allele_length, levels = bin_labels)
chrom <- config[match(polymorphism_group$locus, config[, 6]), 1]
chr_counts <- as.data.frame.matrix(table(chrom, polymorphism_group$group))
chr_counts <- data.frame(chromosome = rownames(chr_counts), chr_counts,
                         check.names = FALSE, row.names = NULL)
chr_counts <- chr_counts[, c("chromosome", "polymorphic", "monomorphic")]
colnames(chr_counts) <- c("chromosome", "pSTR", "mSTR")
chr_order  <- c(1:22, "X", "Y")
chr_counts <- chr_counts[match(chr_order, chr_counts$chromosome), ]
chr_counts <- chr_counts[!is.na(chr_counts$chromosome), ]
write.table(chr_counts, "chromosome_counts.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

## exact Wilcoxon p behind Figures 1d / 1e  (overall + per motif) -------------
fig1de_p <- do.call(rbind, lapply(c("Overall", period_labels), function(lbl) {
  s <- if (lbl == "Overall") fig1 else fig1[fig1$period_size == match(lbl, period_labels) + 1, ]
  data.frame(set = lbl,
             p_genotyping_rate = suppressWarnings(wilcox.test(genotyping_rate ~ group, data = s)$p.value),
             p_log2DP          = suppressWarnings(wilcox.test(log2(meanDP + 1) ~ group, data = s)$p.value))
}))
write.table(fig1de_p, "Fig2_tests.tsv",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

## QC(a): monomorphic loci that actually carry >=2 alleles --------------------
mono_loci <- polymorphism_group$locus[polymorphism_group$group == "monomorphic"]
mono_n_alleles <- vapply(mono_loci, function(L)
  length(unique(unlist(strsplit(na.omit(GT[L, ]), "\\|")))), integer(1))
mono_multi <- data.frame(locus = mono_loci[mono_n_alleles >= 2])
write.table(mono_multi, "mono_multiallele_loci.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

H <- fig1$Heterozygosity[fig1$group == "polymorphic"]
het_thr <- do.call(rbind, c(
  list(data.frame(group = "pSTR_total", H_gt0.1 = 100 * mean(H > 0.1), H_ge0.1 = 100 * mean(H >= 0.1))),
  lapply(period_levels, function(ms) {
    h <- fig1$Heterozygosity[fig1$group == "polymorphic" & fig1$period_size == ms]
    data.frame(group = period_labels[ms - 1], H_gt0.1 = 100 * mean(h > 0.1), H_ge0.1 = 100 * mean(h >= 0.1))
  })))

expressed_meanDP <- rowSums(DP[, -1]) / pmax(rowSums(DP[, -1] > 0), 1)
chk <- data.frame(len = fig1$reference_allele_length, grp = fig1$group,
                  dp0 = log2(fig1$meanDP + 1),
                  dpE = log2(expressed_meanDP[match(fig1$locus, DP$locus)] + 1))
dp_len_r <- do.call(rbind, lapply(group_levels, function(grp)
  data.frame(group = grp,
             r_DP_with0     = cor(chk$len[chk$grp == grp], chk$dp0[chk$grp == grp]),
             r_DP_expressed = cor(chk$len[chk$grp == grp], chk$dpE[chk$grp == grp]))))

## ---- master reference file --------------------------------------------------
ung <- nrow(loci_no_expression)
poly_bin <- cut(fig1$Heterozygosity, c(-Inf, 0, 0.1, 0.2, 0.3, 0.5, Inf),
                labels = c("Ho=0", "(0,0.1]", "(0.1,0.2]", "(0.2,0.3]", "(0.3,0.5]", ">0.5"))
poly_strat <- do.call(rbind, lapply(levels(poly_bin), function(L) {
  s <- fig1[poly_bin == L, ]
  if (!nrow(s)) return(NULL)
  data.frame(Ho_bin = L, n_loci = nrow(s),
             mean_genotyping_rate = mean(s$genotyping_rate),
             mean_DP = mean(s$meanDP), median_DP = median(s$meanDP))
}))
write.table(poly_strat, "dp_quality_by_polymorphism_bin.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
sp_dp <- suppressWarnings(cor.test(fig1$Heterozygosity, fig1$meanDP,          method = "spearman"))
sp_gr <- suppressWarnings(cor.test(fig1$Heterozygosity, fig1$genotyping_rate, method = "spearman"))
kw_dp <- kruskal.test(meanDP ~ Ho_bin, data = data.frame(meanDP = fig1$meanDP, Ho_bin = poly_bin))
kw_gr <- kruskal.test(genotyping_rate ~ Ho_bin, data = data.frame(genotyping_rate = fig1$genotyping_rate, Ho_bin = poly_bin))
tests <- list(sp_dp, sp_gr, kw_dp, kw_gr)
write.table(data.frame(test = c("Spearman_DP","Spearman_GR","Kruskal_Wallis_DP","Kruskal_Wallis_GR"),
   estimate_or_statistic = c(unname(sp_dp$estimate),unname(sp_gr$estimate),unname(kw_dp$statistic),unname(kw_gr$statistic)),
   P = vapply(tests, function(z) if (z$p.value == 0) "<1e-300" else format(z$p.value, digits=7), "")),
   "Ho_tests.tsv", row.names=FALSE, sep="\t", quote=FALSE)

library(patchwork)
library(ggplot2)

# White background, no grid, thin black axes, sans-serif, sizes tuned for a
# ~half-to-full-width figure at final print size (>= 7 pt).
theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(
    axis.title   = element_text(colour = "black", size = 9),
    axis.text    = element_text(colour = "black", size = 8),
    axis.line    = element_line(colour = "black", linewidth = 0.4),
    axis.ticks   = element_line(colour = "black", linewidth = 0.4),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text   = element_text(colour = "black", size = 8, margin = margin(2,0,2,0)),
    legend.position = "none",
    plot.margin  = margin(4, 6, 2, 4),
    plot.tag     = element_text(face = "bold", size = 11))

grp_cols <- c(polymorphic = "#2D6DB1", monomorphic = "#E69F00")

## Format the Wilcoxon p-value label as P < 2e-16 style (italic P, superscript).
## stat_compare_means prints ggpubr's default; we override to a clean label by
## precomputing per-facet p and placing it with geom_text.
pval_lab <- function(p) {
  ifelse(p < 2.2e-16, "italic(P) < 2 %*% 10^-16",
         sprintf("italic(P) == %.1e", p))     # fallback; rarely triggered here
}
pdat <- do.call(rbind, lapply(period_labels, function(lbl) {
  s <- fig1[fig1$period_f == lbl, ]
  data.frame(period_f = factor(lbl, levels = period_labels),
             p_gr = wilcox.test(genotyping_rate ~ group, s)$p.value,
             p_dp = wilcox.test(log2(meanDP + 1) ~ group, s)$p.value)
}))
pdat$lab_gr <- pval_lab(pdat$p_gr)
pdat$lab_dp <- pval_lab(pdat$p_dp)

y_gr <- max(fig1$genotyping_rate) * 1.02
y_dp <- max(log2(fig1$meanDP + 1)) * 1.02

## ---- Panel A : genotyping rate ---------------------------------------------
pA <- ggplot(fig1, aes(group_f, genotyping_rate, fill = group_f)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.65) +
  facet_grid(~ period_f) +
  geom_text(data = pdat, aes(x = 1.5, y = y_gr, label = lab_gr),
            parse = TRUE, size = 2.4, inherit.aes = FALSE) +
  scale_fill_manual(values = grp_cols) +
  scale_x_discrete(labels = c(polymorphic = "pSTR", monomorphic = "mSTR")) +
  labs(x = NULL, y = "Genotyping rate") +
  theme_jgg +
  theme(axis.text.x = element_text(angle = 0))

## ---- Panel B : log2 DP ------------------------------------------------------
pB <- ggplot(fig1, aes(group_f, log2(meanDP + 1), fill = group_f)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.65) +
  facet_grid(~ period_f) +
  geom_text(data = pdat, aes(x = 1.5, y = y_dp, label = lab_dp),
            parse = TRUE, size = 2.4, inherit.aes = FALSE) +
  scale_fill_manual(values = grp_cols) +
  scale_x_discrete(labels = c(polymorphic = "pSTR", monomorphic = "mSTR")) +
  labs(x = NULL, y = expression(log[2]*"(mean DP + 1)")) +
  theme_jgg +
  theme(axis.text.x = element_text(angle = 0))

## ---- Compose A over B -------------------------------------------------------
fig1_AB <- pA / pB + plot_annotation(tag_levels = "A")

## Export as vector PDF. Width ~ 180 mm (double column) -> 7.1 in; height to taste.
ggsave("Fig2.pdf", fig1_AB, width = 7.1, height = 6.2, device = cairo_pdf)
# grey92 strips), cairo_pdf vector export.

stopifnot(exists("fig1"), exists("dp_bin_df"))

library(ggplot2)
library(patchwork)
library(ggpubr)      # stat_cor (Fig. S5)

theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(
    axis.title      = element_text(colour = "black", size = 9),
    axis.text       = element_text(colour = "black", size = 8),
    axis.line       = element_line(colour = "black", linewidth = 0.4),
    axis.ticks      = element_line(colour = "black", linewidth = 0.4),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text      = element_text(colour = "black", size = 8, margin = margin(2, 2, 2, 2)),
    legend.title    = element_text(size = 8),
    legend.text     = element_text(size = 7),
    legend.key.size = unit(3, "mm"),
    plot.subtitle   = element_text(size = 7, hjust = 0, margin = margin(b = 2)),
    plot.tag        = element_text(face = "bold", size = 11))

grp_labeller <- as_labeller(c(polymorphic = "pSTR", monomorphic = "mSTR"))

#   A = log2 DP by heterozygosity bin ; B = genotyping rate by heterozygosity bin
#   (the GR panel is new; the DP panel mirrors dp_quality_by_polymorphism_bin)
poly_bin <- cut(fig1$Heterozygosity,
                breaks = c(-Inf, 0, 0.1, 0.2, 0.3, 0.5, Inf),
                labels = c("0", "(0,0.1]", "(0.1,0.2]", "(0.2,0.3]", "(0.3,0.5]", ">0.5"))
s1 <- data.frame(Ho_bin = poly_bin,
                 logDP  = log2(fig1$meanDP + 1),
                 GR     = fig1$genotyping_rate)

# Spearman correlation on the continuous heterozygosity (the trend the text cites)
rho_dp <- suppressWarnings(cor(fig1$Heterozygosity, fig1$meanDP,          method = "spearman"))
rho_gr <- suppressWarnings(cor(fig1$Heterozygosity, fig1$genotyping_rate, method = "spearman"))

# sequential blues so the ordinal bins read low -> high (ColorBrewer Blues, 6-class)
blues6 <- c("#EFF3FF", "#C6DBEF", "#9ECAE1", "#6BAED6", "#3182BD", "#08519C")

pS1a <- ggplot(s1, aes(Ho_bin, logDP, fill = Ho_bin)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.7) +
  scale_fill_manual(values = blues6, guide = "none") +
  labs(x = NULL, y = expression(log[2] * "(mean DP + 1)"),
       subtitle = bquote("Spearman " * italic(rho) == .(round(rho_dp, 2)))) +
  theme_jgg +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

pS1b <- ggplot(s1, aes(Ho_bin, GR, fill = Ho_bin)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.7) +
  scale_fill_manual(values = blues6, guide = "none") +
  labs(x = "Heterozygosity", y = "Genotyping rate",
       subtitle = bquote("Spearman " * italic(rho) == .(round(rho_gr, 2)))) +
  theme_jgg +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

figS1 <- pS1a / pS1b + plot_annotation(tag_levels = "A")
ggsave("FigS2.pdf", figS1, width = 5, height = 5.6, device = cairo_pdf)

figS2 <- ggplot(dp_bin_df, aes(motif_length, reference_allele_length, fill = meanDP)) +
  facet_wrap(~ group, nrow = 2, labeller = grp_labeller) +
  geom_tile(colour = "grey85", linewidth = 0.3) +
  geom_text(aes(label = label), colour = "black", size = 2.4) +
  scale_fill_gradient(low = "white", high = "firebrick3",
                      na.value = "grey92", name = "Mean DP") +
  coord_fixed() +
  labs(x = "Motif length", y = "Reference-allele length (bp)") +
  theme_jgg +
  theme(legend.position = "right")
ggsave("FigS3.pdf", figS2, width = 4.8, height = 6.2, device = cairo_pdf)

#   A = genotyping rate ; B = log2 DP ; each faceted pSTR | mSTR with Pearson r
pS4a <- ggplot(fig1, aes(reference_allele_length, genotyping_rate)) +
  geom_smooth(method = "lm", formula = y ~ x,
              colour = "#2D6DB1", fill = "grey80", linewidth = 0.6) +
  facet_grid(~ group_f, scales = "free", labeller = grp_labeller) +
  stat_cor(method = "pearson", size = 2.6,
           label.x.npc = "left", label.y.npc = "top") +
  labs(x = NULL, y = "Genotyping rate") +
  theme_jgg

pS4b <- ggplot(fig1, aes(reference_allele_length, log2(meanDP + 1))) +
  geom_smooth(method = "lm", formula = y ~ x,
              colour = "#2D6DB1", fill = "grey80", linewidth = 0.6) +
  facet_grid(~ group_f, scales = "free", labeller = grp_labeller) +
  stat_cor(method = "pearson", size = 2.6,
           label.x.npc = "left", label.y.npc = "top") +
  labs(x = "Reference-allele length (bp)", y = expression(log[2] * "(mean DP + 1)")) +
  theme_jgg

figS4 <- pS4a / pS4b + plot_annotation(tag_levels = "A")
ggsave("FigS5.pdf", figS4, width = 6, height = 5.6, device = cairo_pdf)

cat("Wrote FigS2.pdf, FigS3.pdf, FigS5.pdf (theme_jgg, cairo_pdf).\n")
write.table(config[config$V6%in%polymorphism_group$locus[polymorphism_group$group=="polymorphic"],c(1,2,3,6)],
            file = "pSTR_coordinates.tsv",col.names = F,row.names = F,quote = F,sep = "\t")
if (identical(Sys.getenv("RNASTR_HEATMAP", "yes"), "yes")) {
library(cowplot)
library(grid)        # for editing/Extracting gtable grobs
library(pheatmap)
library(ggplot2)
dp_mat <- function(grp) {
  loci <- expr_df$locus[expr_df$group == grp]
  log2(t(as.matrix(DP[match(loci, DP$locus), -1])) + 1)
}

## ---- ONE toggle: layout direction ------------------------------------------
## "v" = stacked vertically (A on top, B below)  -> better for wide heatmaps
## "h" = side by side (A left, B right)
S3_LAYOUT <- "v"

## ---- shared colour scale across BOTH panels (required for fair comparison) --
.rng  <- range(c(dp_mat("polymorphic"), dp_mat("monomorphic")), na.rm = TRUE)
.brks <- seq(.rng[1], .rng[2], length.out = 51)
.cols <- colorRampPalette(c("navy", "white", "firebrick3"))(50)

## build one pheatmap gtable; legend kept only for the panel we harvest it from
ph_gtable <- function(grp, with_legend) {
  pheatmap(dp_mat(grp),
           show_rownames = TRUE, show_colnames = FALSE,
           cluster_rows = FALSE, cluster_cols = FALSE,
           fontsize_row = 7.5, angle_row = 90,
           color = .cols, breaks = .brks,
           legend = with_legend, silent = TRUE)$gtable
}

## panels WITHOUT legends (so neither carries its own colour bar)
g_poly <- ph_gtable("polymorphic", with_legend = FALSE)
g_mono <- ph_gtable("monomorphic", with_legend = FALSE)

## a full pheatmap WITH legend, from which we extract just the legend grob
g_leg_full <- ph_gtable("polymorphic", with_legend = TRUE)
leg_grob   <- gtable::gtable_filter(g_leg_full, "legend")   # the colour bar only

## assemble the two heatmaps, tagged A / B
panels <- plot_grid(
  g_poly, g_mono,
  labels = c("A", "B"), label_size = 18,
  ncol = if (S3_LAYOUT == "h") 2 else 1,
  rel_widths  = if (S3_LAYOUT == "h") c(1, 1) else 1,
  rel_heights = if (S3_LAYOUT == "h") 1 else c(1, 1)
)

## attach the single shared legend on the right
figS3 <- plot_grid(panels, leg_grob, ncol = 2, rel_widths = c(1, 0.08))

## size: wide heatmaps -> tall when stacked, wide when side by side
.w <- if (S3_LAYOUT == "h") 26 else 15
.h <- if (S3_LAYOUT == "h") 14 else 24
library(ragg)
agg_png("FigS4.png",
        width = .w, height = .h, units = "in", res = 200)
print(figS3)
dev.off()
}

pstr_bed <- expr_df[expr_df$group=="polymorphic", c("chr","start","end","locus")]
pstr_bed$start <- pstr_bed$start - 1L
pstr_bed <- pstr_bed[order(as.character(pstr_bed$chr), pstr_bed$start, pstr_bed$end), ]
stopifnot(all(pstr_bed$start >= 0), all(pstr_bed$end > pstr_bed$start))
write.table(pstr_bed,"pSTR_0based.bed",sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
