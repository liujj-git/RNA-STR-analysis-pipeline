# Genomic distribution and motif patterns | Fig. 3, S7-S9, Table S5
# Run from the repository root with Rscript run.R 03.

library(readxl)
library(tidyr)
library(vcfR)
library(ggplot2)

make_optional_figs <- FALSE   # TRUE to also draw intergenic motif panels + biotype pie

base_theme <- theme_bw() +
  theme(axis.title   = element_text(face = "bold", colour = "black", size = 15),
        axis.title.x = element_text(face = "bold", colour = "black", size = 12),
        axis.title.y = element_text(face = "bold", colour = "black", size = 12),
        axis.text.x  = element_text(face = "bold", colour = "black", size = 10),
        axis.text.y  = element_text(face = "bold", colour = "black", size = 10))

region_levels <- c("CDS", "5_UTR", "3_UTR", "intron", "intergenic")
period_levels <- 2:6
period_labels <- c("Di", "Tri", "Tetra", "Penta", "Hexa")
fct_region <- function(x) factor(x, levels = region_levels)
fct_period <- function(x) factor(x, levels = period_levels, labels = period_labels)

# 0. Inputs
pSTR_list  <- read.table(prior("01", "locus_list.polymorphic.txt"))
pSTR_group <- read.table(prior("02", "STR_annotation_group.txt"), header = TRUE,
                         sep = "\t", quote = "", stringsAsFactors = FALSE)
config <- read.table(input("GRCh38.hipstr_reference.refine.bed"))
config <- config[config[, 6] %in% pSTR_list[, 1], ]
config$reference_allele_length <- config[, 3] - config[, 2] + 1

m <- match(pSTR_list[, 1], pSTR_group$locus)
mc <- match(pSTR_list[, 1], config[, 6])

genetic_character_df <- data.frame(
  locus                   = pSTR_list[, 1],
  gene_id                 = pSTR_group$gene_id[m],
  feature                 = pSTR_group$final_group[m],
  biotype                 = pSTR_group$biotype[m],
  intergenic_subtype      = pSTR_group$intergenic_subtype[m],
  period_size             = config[mc, 4],
  ncopy                   = config[mc, 5],
  reference_allele_length = config$reference_allele_length[mc],
  motif                   = config[mc, 7],
  stringsAsFactors = FALSE)
write.table(genetic_character_df, "genetic_character_df.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

biotype_df <- genetic_character_df$biotype
biotype_df[biotype_df == "protein_coding"] <- "mRNA (protein_coding)"
biotype_df[is.na(biotype_df)] <- "NoAnnotation"
biotype_df <- as.data.frame(table(biotype_df))
colnames(biotype_df) <- c("biotype", "counts")
biotype_df$percentage <- biotype_df$counts / sum(biotype_df$counts)
biotype_df$label <- paste0(biotype_df$counts, " (", round(biotype_df$percentage, 4) * 100, "%)")
biotype_df <- biotype_df[order(biotype_df$percentage, decreasing = TRUE), ]
biotype_df$biotype <- factor(biotype_df$biotype, levels = as.character(biotype_df$biotype))

gc <- genetic_character_df
gc$region <- fct_region(gc$feature)
gc$period <- fct_period(gc$period_size)

build_counts <- function(sub) {
  regions <- intersect(region_levels, as.character(unique(sub$region)))
  do.call(rbind, lapply(regions, function(rg) {
    pc <- as.data.frame(table(period = droplevels(sub$period[sub$region == rg])))
    data.frame(region = rg, period = pc$period, count = pc$Freq,
               pct_within_region = pc$Freq / sum(pc$Freq))
  }))
}
build_label <- function(sub) {
  regions <- intersect(region_levels, as.character(unique(sub$region)))
  rs <- vapply(regions, function(rg) sum(sub$region == rg), numeric(1))
  data.frame(region = regions, region_sum = rs, pct_within_biotype = rs / sum(rs))
}

scopes <- list(total = gc,
               protein_coding = gc[gc$biotype %in% "protein_coding", ],
               lncRNA = gc[gc$biotype %in% "lncRNA", ])
counts_df <- do.call(rbind, Map(function(b, s) data.frame(biotype = b, build_counts(s)),
                                names(scopes), scopes))
label_df  <- do.call(rbind, Map(function(b, s) data.frame(biotype = b, build_label(s)),
                                names(scopes), scopes))
rownames(counts_df) <- NULL; rownames(label_df) <- NULL
counts_df$region <- fct_region(counts_df$region)
label_df$region  <- fct_region(label_df$region)
label_df$label   <- paste0(label_df$region_sum, " (", round(label_df$pct_within_biotype, 4) * 100, "%)")

# 4. Reference allele length & copy number distributions
ral_df <- rbind(gc[, c("feature", "period_size", "reference_allele_length")],
                data.frame(feature = "Total", gc[, c("period_size", "reference_allele_length")]))
ral_df$feature <- factor(ral_df$feature, levels = c(region_levels, "Total"))
ral_df$period_size <- fct_period(ral_df$period_size)
ral_df <- ral_df[ral_df$reference_allele_length <= 100, ]   # display threshold

ncopy_df <- rbind(gc[, c("feature", "period_size", "ncopy")],
                  data.frame(feature = "Total", gc[, c("period_size", "ncopy")]))
ncopy_df$feature <- factor(ncopy_df$feature, levels = c(region_levels, "Total"))
ncopy_df$period_size <- fct_period(ncopy_df$period_size)
ncopy_df <- ncopy_df[ncopy_df$ncopy <= 50, ]                # display threshold

## overall (Figures 2b/2c) ---------------------------------------------------

# canonical pattern = first (sorted) of all rotations of the motif and its
# reverse complement; multi-motif ("/") entries are dropped.
motif_pattern <- data.frame(
  motif = unique(genetic_character_df$motif[!grepl("/", genetic_character_df$motif)]),
  motif_pattern = NA_character_, stringsAsFactors = FALSE)
comp <- c(A = "T", T = "A", C = "G", G = "C")
for (p in seq_len(nrow(motif_pattern))) {
  if (!is.na(motif_pattern$motif_pattern[p])) next
  raw <- strsplit(motif_pattern$motif[p], "")[[1]]
  cp  <- rev(comp[raw])
  reps <- character(0)
  for (i in seq_along(raw)) {
    rr <- c(raw[i:length(raw)], raw[seq_len(i - 1)])
    cc <- c(cp[i:length(cp)],  cp[seq_len(i - 1)])
    reps <- c(reps, paste(rr, collapse = ""), paste(cc, collapse = ""))
  }
  reps <- sort(unique(reps))
  motif_pattern$motif_pattern[motif_pattern$motif %in% reps] <- reps[1]
}
motif_df <- data.frame(locus = genetic_character_df$locus,
                       feature = genetic_character_df$feature,
                       motif = genetic_character_df$motif, stringsAsFactors = FALSE)
motif_df$pattern <- motif_pattern$motif_pattern[match(motif_df$motif, motif_pattern$motif)]
motif_df <- na.omit(motif_df)
motif_df$period_size <- nchar(motif_df$pattern)
write.table(motif_df, "motif_df.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# counts per region (within-region percentage), top 10 patterns per motif length
motif_df2 <- do.call(rbind, lapply(unique(motif_df$feature), function(g) {
  t <- as.data.frame(table(pattern = motif_df$pattern[motif_df$feature == g]))
  data.frame(group = g, pattern = as.character(t$pattern), counts = t$Freq,
             percentage = t$Freq / sum(t$Freq), stringsAsFactors = FALSE)
}))
motif_df2$period_size <- nchar(motif_df2$pattern)
keep_patterns <- unlist(lapply(period_levels, function(i) {
  pp <- unique(motif_df2$pattern[motif_df2$period_size == i])
  pp[seq_len(min(10, length(pp)))]
}))
motif_df2 <- motif_df2[motif_df2$pattern %in% keep_patterns, ]
motif_df2$group <- fct_region(motif_df2$group)
motif_df2$period_size <- fct_period(motif_df2$period_size)

write.table(counts_df, "region_by_biotype.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

lr <- expand.grid(period = period_labels, region = region_levels, stringsAsFactors = FALSE)
lr$mean_ref_length <- mapply(function(p, r)
  mean(ral_df$reference_allele_length[ral_df$feature == r & ral_df$period_size == p]), lr$period, lr$region)
lr$mean_copy_number <- mapply(function(p, r)
  mean(ncopy_df$ncopy[ncopy_df$feature == r & ncopy_df$period_size == p]), lr$period, lr$region)
write.table(lr, "allele_length_repeat_by_region.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

mt <- as.data.frame(table(region = motif_df$feature, period_size = motif_df$period_size, pattern = motif_df$pattern))
mt <- mt[mt$Freq > 0, ]
mt$pct_within_region_period <- ave(mt$Freq, mt$region, mt$period_size, FUN = function(x) x / sum(x))
mt$pct_within_region        <- ave(mt$Freq, mt$region, FUN = function(x) x / sum(x))
mt <- mt[order(mt$region, mt$period_size, -mt$Freq), ]
write.table(mt, "motif_pattern_counts.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

## master reference file ------------------------------------------------------
gcf <- genetic_character_df
u_f <- gcf$ncopy[gcf$ncopy <= 50]                                      # repeat-unit display filter
b_f <- gcf$reference_allele_length[gcf$reference_allele_length <= 100]  # length display filter
pct_intron <- function(bt) {
  s <- label_df[label_df$biotype == bt & label_df$region == "intron", "pct_within_biotype"]
  if (length(s)) 100 * s else NA
}
trihexa_frac <- function(rg) {
  d <- counts_df[counts_df$biotype == "total" & counts_df$region == rg, ]
  100 * sum(d$count[d$period %in% c("Tri", "Hexa")]) / sum(d$count)
}
motif_pct <- function(rg, per, pat) {
  v <- mt$pct_within_region_period[mt$region == rg & mt$period_size == per & mt$pattern == pat]
  if (length(v)) 100 * v else 0
}

gcf <- genetic_character_df
func_reg <- c("CDS","5_UTR"); bg_reg <- c("intron","intergenic")
for (per in period_labels) {
  ps <- which(period_labels==per)+1
  for (metric in c("reference_allele_length","ncopy")) {
    a <- gcf[[metric]][gcf$period_size==ps & gcf$feature %in% func_reg]
    b <- gcf[[metric]][gcf$period_size==ps & gcf$feature %in% bg_reg]
    if (length(a)>2 && length(b)>2) {
      p <- wilcox.test(a,b)$p.value
      cat(sprintf("%-5s %-22s funct(med=%.1f,n=%d) vs bg(med=%.1f,n=%d)  P=%.2e\n",
                  per, metric, median(a), length(a), median(b), length(b), p))
    }
  }
}
library(patchwork)

theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(axis.title = element_text(colour="black", size=9),
        axis.text  = element_text(colour="black", size=8),
        axis.line  = element_line(colour="black", linewidth=0.4),
        axis.ticks = element_line(colour="black", linewidth=0.4),
        strip.background = element_rect(fill="grey92", colour=NA),
        strip.text = element_text(colour="black", size=8, margin=margin(2,2,2,2)),
        legend.title = element_text(size=8), legend.text = element_text(size=7),
        legend.key.size = unit(3,"mm"),
        plot.tag = element_text(face="bold", size=11))

motif_cols <- c(Di="#2D6DB1", Tri="#D7263D", Tetra="#2E933C", Penta="#3FA7D6", Hexa="#7B5EA7")

region_lab <- c(CDS="CDS", "5_UTR"="5\u2032 UTR", "3_UTR"="3\u2032 UTR",
                intron="intron", intergenic="intergenic")  # prime symbols

## --- A: region composition (stacked, motif-coloured) ---
dA <- counts_df[counts_df$biotype=="total", ]
lA <- label_df[label_df$biotype=="total", ]
pA <- ggplot(dA, aes(region, pct_within_region, fill=period)) +
  geom_bar(stat="identity", position="fill", colour="black", linewidth=0.25) +
  geom_text(data=lA, aes(region, 1.02, label=label), inherit.aes=FALSE,
            vjust=0, size=2.1) +
  scale_fill_manual(values=motif_cols, name="Motif") +
  scale_x_discrete(labels=region_lab) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.08))) +
  labs(x=NULL, y="Proportion") + theme_jgg +
  theme(axis.text.x=element_text(angle=30, hjust=1))

## --- B: reference-allele length (overall) ---
pB <- ggplot(ral_df[ral_df$feature=="Total", ],
             aes(reference_allele_length, fill=period_size)) +
  geom_density(alpha=0.45, linewidth=0.3) +
  scale_fill_manual(values=motif_cols, name="Motif") +
  coord_cartesian(xlim=c(0,100), ylim=c(0,0.2)) +
  labs(x="Reference-allele length (bp)", y="Density") + theme_jgg

## --- C: reference-allele copy number (overall) ---
pC <- ggplot(ncopy_df[ncopy_df$feature=="Total", ],
             aes(ncopy, fill=period_size)) +
  geom_density(alpha=0.45, linewidth=0.3) +
  scale_fill_manual(values=motif_cols, name="Motif") +
  coord_cartesian(xlim=c(0,50), ylim=c(0,0.6)) +
  labs(x="Reference-allele copy number", y="Density") + theme_jgg

## --- D: motif patterns (region x motif facet) ---
dD <- motif_df2
dD$group <- factor(dD$group, levels=region_levels, labels=region_lab[region_levels])
pD <- ggplot(dD, aes(reorder(pattern, counts, decreasing=TRUE), counts, fill=period_size)) +
  geom_bar(stat="identity") +
  facet_grid(group ~ period_size, scales="free") +
  scale_fill_manual(values=motif_cols, guide="none") +
  labs(x="Motif pattern", y="Counts") + theme_jgg +
  theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1, size=6))

## --- compose: (A B C) top row, D full-width bottom ---
top <- pA + pB + pC + plot_layout(widths=c(1,1,1), guides="collect")
fig2 <- (top / pD) + plot_layout(heights=c(1,1.6)) +
  plot_annotation(tag_levels="A") &
  theme(legend.position="right")

ggsave("Fig3.pdf", fig2, width=7.1, height=8.0, device=cairo_pdf)

# keep all biotypes; clean labels; log10 y so the small classes are visible
bt6 <- biotype_df
bt6$biotype <- factor(bt6$biotype, levels=bt6$biotype[order(bt6$counts, decreasing=TRUE)])
figS6 <- ggplot(bt6, aes(biotype, counts)) +
  geom_col(fill="#2D6DB1", colour="black", linewidth=0.3, width=0.7) +
  geom_text(aes(label=label), vjust=-0.4, size=2.2) +
  scale_y_continuous(expand=expansion(mult=c(0,0.12))) +
  labs(x="Transcript biotype", y="pSTR count") + theme_jgg +
  theme(axis.text.x=element_text(angle=40, hjust=1, size=7))
ggsave("FigS7.pdf", figS6, width=7, height=4.2, device=cairo_pdf)

d7 <- counts_df[counts_df$biotype %in% c("protein_coding","lncRNA"), ]
l7 <- label_df[label_df$biotype %in% c("protein_coding","lncRNA"), ]
bt_lab <- c(protein_coding="mRNA (protein-coding)", lncRNA="lncRNA")
figS7 <- ggplot(d7, aes(region, pct_within_region, fill=period)) +
  geom_bar(stat="identity", position="fill", colour="black", linewidth=0.25) +
  facet_wrap(~biotype, nrow=1, labeller=as_labeller(bt_lab), scales="free_x") +
  scale_fill_manual(values=motif_cols, name="Motif", drop=FALSE) +
  scale_x_discrete(labels=region_lab) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.02))) +
  labs(x=NULL, y="Proportion") + theme_jgg +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=7))
ggsave("FigS8.pdf", figS7, width=7, height=4, device=cairo_pdf)

d8a <- ral_df[ral_df$feature!="Total", ]
d8a$feature <- factor(d8a$feature, levels=region_levels, labels=region_lab[region_levels])
s8a <- ggplot(d8a, aes(reference_allele_length, colour=period_size)) +
  geom_density(linewidth=0.6) + facet_wrap(~feature, nrow=1) +
  scale_colour_manual(values=motif_cols, name="Motif") +
  coord_cartesian(xlim=c(0,100), ylim=c(0,0.2)) +
  labs(x="Reference-allele length (bp)", y="Density") + theme_jgg

d8b <- ncopy_df[ncopy_df$feature!="Total", ]
d8b$feature <- factor(d8b$feature, levels=region_levels, labels=region_lab[region_levels])
s8b <- ggplot(d8b, aes(ncopy, colour=period_size)) +
  geom_density(linewidth=0.6) + facet_wrap(~feature, nrow=1) +
  scale_colour_manual(values=motif_cols, name="Motif") +
  coord_cartesian(xlim=c(0,50), ylim=c(0,0.6)) +
  labs(x="Reference-allele copy number", y="Density") + theme_jgg

figS8 <- (s8a / s8b) + plot_layout(guides="collect") +
  plot_annotation(tag_levels="A") & theme(legend.position="right")
ggsave("FigS9.pdf", figS8, width=9, height=6, device=cairo_pdf)
